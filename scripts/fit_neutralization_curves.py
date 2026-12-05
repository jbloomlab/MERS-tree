"""Fit neutralization curves with neutcurve and plot the curves of each assay.

Reads the tidy neutralization data (fraction infectivity of each spike versus the concentration of
the inhibitor in each assay), fits a Hill curve to each spike in each assay with ``neutcurve`` (to
each replicate and to the mean over replicates), writes the fit parameters including the IC50s,
and makes one SVG with the curves of all assays. The mutations of each spike in the data are checked
against the spikes the pipeline translates from GenBank, since those mutations label the strains in
the figures.

The SVG is a grid of panels with a column for each assay in the config (``neutcurve.assays``) and a
row for each set (``neutcurve.sets``): the spike with no mutations (the reference spike named by
``neutcurve.reference_label``, in black) plus the spikes of the strains for experimental validation
with that set's ``experimental_group``. Strains with host camel are blue and
strains with host human are different shades from orange to dark red, each curve with its own
marker. A spike that two strains share (identical spike proteins) is one dataset, shown in the row of
each strain's group under that strain's name. Like a ggplot facet grid, the columns have titles
above them and the rows have titles to the right of them in gray strips; the legend of each row is
to the right of its title, and a note about the data shown more than once is at the bottom.

Called by Snakemake rule ``fit_neutralization_curves``.
"""

import sys
import textwrap
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import neutcurve
import numpy as np
import pandas as pd
from matplotlib.colors import to_hex
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

# ---------------------------------------------------------------------------
# Snakemake interface
# ---------------------------------------------------------------------------
data_path = snakemake.input.data
validation_path = snakemake.input.validation_spikes
ic50s_path = Path(snakemake.output.ic50s)
svg_path = Path(snakemake.output.svg)
log_path = snakemake.log[0]
cfg = snakemake.params.neutcurve

sys.stdout = sys.stderr = open(log_path, "w")

# SVGs are made reproducible with a fixed hash salt (instead of random IDs) and no date
SVG_HASHSALT = "MERS-tree"
# fixed SVG metadata: no creation date, and a fixed Creator so that the matplotlib
# version is not written into the file (it would change the SVG on every upgrade)
SVG_METADATA = {"Date": None, "Creator": "matplotlib"}
FLOAT_FORMAT = "%.4g"  # number format of the written fit parameters
# layout of the figure (inches)
PANEL_WIDTH_IN = 2.45
PANEL_HEIGHT_IN = 1.7
PANEL_COL_GAP_IN = 0.3  # space between columns of panels
PANEL_ROW_GAP_IN = 0.15  # space between rows of panels
MARGIN_LEFT_IN = 0.9  # space left of the panels for the y-axis label and tick labels
MARGIN_BOTTOM_IN = 0.8  # space below the panels for the x tick labels and x-axis labels
MARGIN_TOP_IN = 0.1
MARGIN_RIGHT_IN = 0.1
COL_STRIP_THICKNESS_IN = 0.3  # thickness of the strips with the titles of the columns
ROW_STRIP_THICKNESS_IN = 0.42  # thickness of the strips with the titles of the rows
ROW_STRIP_WRAP_CHARS = 16  # row titles are wrapped to this many characters per line
STRIP_COLOR = "#D9D9D9"  # ggplot's gray85
STRIP_TEXT_COLOR = "#1A1A1A"  # ggplot's gray10
STRIP_FONTSIZE = 10
LEGEND_GAP_IN = 0.15  # space between the row titles and the legends
LEGEND_FONTSIZE = 9
LABEL_FONTSIZE = 11  # axis labels
TICK_FONTSIZE = 10
MARKERSIZE = 5
NOTE_FONTSIZE = 10
NOTE_GAP_IN = 0.1  # space between the x-axis labels and the note
NOTE_WRAP_CHARS = 100  # the note is wrapped to this many characters per line
HOSTS = [
    "human",
    "camel",
]  # hosts that the strains for experimental validation can have

# ---------------------------------------------------------------------------
# Read and check the data
# ---------------------------------------------------------------------------
print(f"Reading {data_path}...")
data = pd.read_csv(data_path, keep_default_na=False)
needed = [
    "assay",
    "mutations",
    "strain",
    "strain_alias",
    "replicate",
    "concentration",
    "concentration_units",
    "fraction_infectivity",
]
if missing := [c for c in needed if c not in data.columns]:
    raise ValueError(f"{data_path} lacks columns {missing}")
for col in ["concentration", "fraction_infectivity"]:
    if not pd.api.types.is_numeric_dtype(data[col]) or not np.isfinite(data[col]).all():
        raise ValueError(f"column {col!r} of {data_path} is not all finite numbers")
if (data["concentration"] <= 0).any():
    raise ValueError(
        "concentrations must be > 0 for neutcurve (the zero-concentration controls "
        "should not be in the data)"
    )
assays = [a["assay"] for a in cfg["assays"]]
if len(set(assays)) != len(assays) or set(data["assay"]) != set(assays):
    raise ValueError(
        f"assays in the data {sorted(set(data['assay']))} differ from the assays "
        f"in the config {sorted(assays)}"
    )
units = data.groupby("assay")["concentration_units"].agg(lambda s: list(s.unique()))
if (units.map(len) != 1).any():
    raise ValueError(f"each assay needs exactly one concentration unit:\n{units}")
units = units.map(lambda u: u[0])
print(f"  {len(data)} rows; assays and concentration units: {units.to_dict()}")

print(f"Reading {validation_path}...")
validation = pd.read_csv(validation_path, sep="\t", dtype=str, keep_default_na=False)
if missing := [
    c
    for c in ["strain", "experimental_group", "host", "spike_mutations"]
    if c not in validation.columns
]:
    raise ValueError(f"{validation_path} lacks columns {missing}")
if not validation["strain"].is_unique:
    raise ValueError(f"strains in {validation_path} are not unique")
if bad_hosts := set(validation["host"]) - set(HOSTS):
    raise ValueError(
        f"hosts in {validation_path} must be in {HOSTS}, not {sorted(bad_hosts)}"
    )

# ---------------------------------------------------------------------------
# Identify the spikes (by their mutations); the full label of each is the neutcurve name of its curves
# ---------------------------------------------------------------------------
spikes = data[["mutations", "strain", "strain_alias"]].drop_duplicates()
if not spikes["mutations"].is_unique:
    raise ValueError(f"spikes are not unique by mutations:\n{spikes}")


def construct_mutations(spike_mutations):
    """Mutations of a spike construct: the pipeline's mutations without ambiguities.

    `experimental_validation_spikes.py` reports a mutation to `X` where the GenBank
    sequence has an ambiguous codon (eg, `H348X` for KM027273.1). Those are unknown
    residues in the deposited sequence rather than mutations of the spike that was
    made, so the experimental data do not list them.
    """
    return {m for m in spike_mutations.split() if not m.endswith("X")}


# The mutations in the data are what the figures print beside each strain, so check
# them against the spikes the pipeline computed from GenBank rather than trusting them
validation_mutations = validation.set_index("strain")["spike_mutations"]
for _, spike in spikes.iterrows():
    for strain in [s for s in [spike["strain"], spike["strain_alias"]] if s]:
        if strain not in validation_mutations.index:
            raise ValueError(
                f"strain {strain!r} in {data_path} is not a strain in {validation_path}"
            )
        expected = construct_mutations(validation_mutations[strain])
        if expected != set(spike["mutations"].split()):
            raise ValueError(
                f"{strain!r} has mutations {spike['mutations']!r} in {data_path} but "
                f"{validation_mutations[strain]!r} in {validation_path}"
            )


def spike_label(row: pd.Series) -> str:
    """Name of a spike's curves: reference label for no mutations, else `strain / alias (mutations)`."""
    if row["mutations"] == "":
        return cfg["reference_label"]
    strains = " / ".join(s for s in [row["strain"], row["strain_alias"]] if s)
    return f"{strains} ({row['mutations']})"


spikes["label"] = spikes.apply(spike_label, axis=1)
if not spikes["label"].is_unique:
    raise ValueError(f"spike labels are not unique:\n{spikes}")
if (spikes["mutations"] == "").sum() != 1:
    raise ValueError(f"expected exactly one spike with no mutations:\n{spikes}")
reference = spikes.loc[spikes["mutations"] == "", "label"].item()
print(f"  {len(spikes)} spikes:")
for label in spikes["label"]:
    print(f"    {label}")

# ---------------------------------------------------------------------------
# Fit the curves
# ---------------------------------------------------------------------------
label_by_mutations = spikes.set_index("mutations")["label"]
fit_data = pd.DataFrame(
    {
        "assay": data["assay"],
        "virus": data["mutations"].map(label_by_mutations),
        "replicate": data["replicate"],
        "concentration": data["concentration"],
        "fraction_infectivity": data["fraction_infectivity"],
    }
)
print(
    f"Fitting curves with neutcurve {neutcurve.__version__}: "
    f"fixtop={cfg['fixtop']}, fixbottom={cfg['fixbottom']}, fixslope={cfg['fixslope']}..."
)
fits = neutcurve.CurveFits(
    fit_data,
    serum_col="assay",
    virus_col="virus",
    replicate_col="replicate",
    conc_col="concentration",
    fracinf_col="fraction_infectivity",
    infectivity_or_neutralized=cfg["infectivity_or_neutralized"],
    fixtop=cfg["fixtop"],
    fixbottom=cfg["fixbottom"],
    fixslope=cfg["fixslope"],
)
params = fits.fitParams(average_only=False, ics=cfg["ics"])

# one row per replicate curve plus one per spike and assay for the fit to the mean
n_curves = fit_data.groupby(["assay", "virus", "replicate"]).ngroups
n_averages = fit_data.groupby(["assay", "virus"]).ngroups
if len(params) != n_curves + n_averages:
    raise ValueError(
        f"{len(params)} fits but expected {n_curves} replicates + {n_averages} averages"
    )

params = params.rename(columns={"serum": "assay"})
params = params.merge(
    spikes.rename(columns={"label": "virus"})[
        ["virus", "mutations", "strain", "strain_alias"]
    ],
    on="virus",
    validate="many_to_one",
)
params["concentration_units"] = params["assay"].map(units)
first = ["assay", "mutations", "strain", "strain_alias", "concentration_units"]
params = params[first + [c for c in params.columns if c not in first + ["virus"]]]

print(f"Writing {len(params)} fits to {ic50s_path}...")
ic50s_path.parent.mkdir(parents=True, exist_ok=True)
params.to_csv(ic50s_path, index=False, float_format=FLOAT_FORMAT)

# an IC50 beyond the tested concentrations is reported at the nearest tested concentration
# with ic50_bound "lower" (true IC50 is above it, ic50_str starts with ">") or "upper"
# (true IC50 is below it, ic50_str starts with "<")
out_of_range = params[
    (params["replicate"] == "average") & (params["ic50_bound"] != "interpolated")
]
print(
    f"{len(out_of_range)} of {n_averages} fits to the mean have an IC50 outside the range:"
)
for _, row in out_of_range.iterrows():
    print(
        f"  {row['assay']}, {row['mutations'] or 'no mutations'}: "
        f"IC50 {row['ic50_str']} {row['concentration_units']}"
    )

# ---------------------------------------------------------------------------
# Panels: the reference spike plus the spikes of the strains of one experimental group
# ---------------------------------------------------------------------------
spike_by_strain = {}  # name of each strain with data -> its row of `spikes`
for _, spike in spikes[spikes["mutations"] != ""].iterrows():
    for name in [spike["strain"], spike["strain_alias"]]:
        if name:
            if name in spike_by_strain:
                raise ValueError(f"strain {name!r} is in the data for two spikes")
            spike_by_strain[name] = spike

colors, markers = cfg["colors"], cfg["markers"]
cmap = matplotlib.colormaps[colors["human_colormap"]]
cmap_lo, cmap_hi = colors["human_colormap_range"]

panels = []  # one dict per set: title and its curves (in plotting and legend order)
for set_cfg in cfg["sets"]:
    group = set_cfg["experimental_group"]
    strains = validation[validation["experimental_group"] == group]
    if strains.empty:
        raise ValueError(f"no strain has experimental_group {group!r}")
    n_camel = (strains["host"] == "camel").sum()
    n_human = (strains["host"] == "human").sum()
    if n_camel > 1:
        raise ValueError(
            f"{group!r} has {n_camel} camel strains but the config has one color and marker for camel"
        )
    if n_human > len(markers["human"]):
        raise ValueError(
            f"{group!r} has {n_human} human strains but only {len(markers['human'])} human markers in the config"
        )
    human_colors = [to_hex(cmap(x)) for x in np.linspace(cmap_lo, cmap_hi, n_human)]
    curves = [
        {
            "virus": reference,
            "label": cfg["reference_label"],
            "color": colors["reference"],
            "marker": markers["reference"],
        }
    ]
    i_human = 0
    for _, strain in strains.iterrows():
        name = strain["strain"]
        if name not in spike_by_strain:
            raise ValueError(f"strain {name!r} of {group!r} has no neutralization data")
        spike = spike_by_strain[name]
        if spike["label"] in [c["virus"] for c in curves]:
            raise ValueError(
                f"two strains of {group!r} have the spike {spike['label']!r}, so its curves would be plotted twice"
            )
        if strain["host"] == "camel":
            color, marker = colors["camel"], markers["camel"]
        else:
            color, marker = human_colors[i_human], markers["human"][i_human]
            i_human += 1
        curves.append(
            {
                "virus": spike["label"],
                "label": f"{name} ({spike['mutations']})",
                "color": color,
                "marker": marker,
            }
        )
    panels.append({"title": set_cfg["title"], "curves": curves})
    print(
        f"Panel {set_cfg['title']!r}: {len(curves)} curves ({n_camel} camel, {n_human} human strains plus the reference)"
    )

shown = [c["virus"] for panel in panels for c in panel["curves"]]
if not_shown := set(spikes["label"]) - set(shown):
    raise ValueError(f"spikes in the data but in no panel: {sorted(not_shown)}")

# note below the plots about the data that are shown more than once
note = [f"The same {cfg['reference_label']} data are shown in each panel."]
for _, spike in spikes[spikes["strain_alias"] != ""].iterrows():
    if shown.count(spike["label"]) < 2:
        raise ValueError(
            f"{spike['label']!r} has an alias but is shown in {shown.count(spike['label'])} panel(s)"
        )
    note.append(
        f"{spike['strain']} and {spike['strain_alias']} have identical spike proteins, "
        "so the same data are shown for both."
    )
note = " ".join(note)
print(f"Note below the plots: {note}")

# ---------------------------------------------------------------------------
# Plot the curves: one figure with a column for each assay and a row for each set
# ---------------------------------------------------------------------------
n_rows, n_cols = len(panels), len(cfg["assays"])
xlabels = [
    (
        f"{a['assay']} dilution"
        if units[a["assay"]] == "dilution"
        else f"{a['assay']} concentration ({units[a['assay']]})"
    )
    for a in cfg["assays"]
]
print(f"Plotting {n_rows} x {n_cols} panels to {svg_path}...")
plots = {
    (irow, icol): (
        None,  # no panel titles: the titles of the columns and rows are the strips drawn below
        [
            {
                "serum": a["assay"],
                "virus": c["virus"],
                "replicate": "average",
                "label": None,  # the legends are drawn to the right of the rows
                "color": c["color"],
                "marker": c["marker"],
            }
            for c in panel["curves"]
        ],
    )
    for irow, panel in enumerate(panels)
    for icol, a in enumerate(cfg["assays"])
}
fig, axes = fits.plotGrid(
    plots,
    xlabel=[""] * len(plots),  # the x-axis label of each column is set below
    ylabel="fraction infectivity",  # one label for all panels
    sharex=False,  # the columns have different concentrations (the rows of a column are matched below)
    markersize=MARKERSIZE,
    labelsize=LABEL_FONTSIZE,
    ticksize=TICK_FONTSIZE,
    no_tight_layout=True,  # the layout is set in inches below
)

# size of the figure and position of the panels, in inches
grid_w = n_cols * PANEL_WIDTH_IN + (n_cols - 1) * PANEL_COL_GAP_IN
grid_h = n_rows * PANEL_HEIGHT_IN + (n_rows - 1) * PANEL_ROW_GAP_IN
fig_w = MARGIN_LEFT_IN + grid_w + ROW_STRIP_THICKNESS_IN + MARGIN_RIGHT_IN
fig_h = MARGIN_BOTTOM_IN + grid_h + COL_STRIP_THICKNESS_IN + MARGIN_TOP_IN
fig.set_size_inches(fig_w, fig_h)
fig.subplots_adjust(
    left=MARGIN_LEFT_IN / fig_w,
    right=(MARGIN_LEFT_IN + grid_w) / fig_w,
    bottom=MARGIN_BOTTOM_IN / fig_h,
    top=(MARGIN_BOTTOM_IN + grid_h) / fig_h,
    wspace=PANEL_COL_GAP_IN / PANEL_WIDTH_IN,
    hspace=PANEL_ROW_GAP_IN / PANEL_HEIGHT_IN,
)

for icol in range(n_cols):
    # the rows of a column share the x axis: same limits, and tick labels and title only on the bottom row
    lo = min(axes[irow, icol].get_xlim()[0] for irow in range(n_rows))
    hi = max(axes[irow, icol].get_xlim()[1] for irow in range(n_rows))
    for irow in range(n_rows):
        axes[irow, icol].set_xlim(lo, hi)
        if irow < n_rows - 1:
            axes[irow, icol].tick_params(axis="x", labelbottom=False)
    axes[-1, icol].set_xlabel(xlabels[icol], fontsize=LABEL_FONTSIZE)


strips = (
    []
)  # (text artist, width, height in inches of its strip) to check that the titles fit


def draw_strip(x0, y0, x1, y1, text, rotation):
    """Gray strip with centered text, like a ggplot facet title; corners are figure fractions."""
    fig.add_artist(
        Rectangle(
            (x0, y0),
            x1 - x0,
            y1 - y0,
            transform=fig.transFigure,
            facecolor=STRIP_COLOR,
            edgecolor="none",
        )
    )
    artist = fig.text(
        (x0 + x1) / 2,
        (y0 + y1) / 2,
        text,
        ha="center",
        va="center",
        rotation=rotation,
        fontsize=STRIP_FONTSIZE,
        color=STRIP_TEXT_COLOR,
    )
    strips.append((artist, (x1 - x0) * fig_w, (y1 - y0) * fig_h))


strip_w, strip_h = ROW_STRIP_THICKNESS_IN / fig_w, COL_STRIP_THICKNESS_IN / fig_h
for icol, a in enumerate(cfg["assays"]):  # column titles above the top row
    pos = axes[0, icol].get_position()
    draw_strip(pos.x0, pos.y1, pos.x1, pos.y1 + strip_h, a["title"], 0)
for irow, panel in enumerate(panels):  # row titles to the right of the last column
    pos = axes[irow, -1].get_position()
    draw_strip(
        pos.x1,
        pos.y0,
        pos.x1 + strip_w,
        pos.y1,
        textwrap.fill(panel["title"], ROW_STRIP_WRAP_CHARS),
        270,
    )
    handles = [
        Line2D(
            [],
            [],
            color=c["color"],
            marker=c["marker"],
            linestyle="-",
            linewidth=1,
            markersize=MARKERSIZE,
            label=c["label"],
        )
        for c in panel["curves"]
    ]
    fig.legend(  # right of the row title, centered vertically on the row
        handles=handles,
        loc="center left",
        bbox_to_anchor=(
            pos.x1 + strip_w + LEGEND_GAP_IN / fig_w,
            (pos.y0 + pos.y1) / 2,
        ),
        bbox_transform=fig.transFigure,
        fontsize=LEGEND_FONTSIZE,
        numpoints=1,
        handlelength=1.5,
        labelspacing=0.3,
        borderaxespad=0,
        borderpad=0,
        frameon=False,
    )

# note below the x-axis labels of the bottom row, left aligned with the panels
fig.canvas.draw()
renderer = fig.canvas.get_renderer()
for artist, width_in, height_in in strips:
    extent = artist.get_window_extent(renderer)
    if extent.width > width_in * fig.dpi or extent.height > height_in * fig.dpi:
        raise ValueError(
            f"title {artist.get_text()!r} does not fit in its strip of {width_in:.2f} x "
            f"{height_in:.2f} inches (it is {extent.width / fig.dpi:.2f} x "
            f"{extent.height / fig.dpi:.2f}); shorten it or change the strip constants"
        )
axes_bottom = min(ax.get_tightbbox(renderer).y0 for ax in axes[-1])  # pixels
fig.text(
    axes[0, 0].get_position().x0,
    fig.transFigure.inverted().transform((0, axes_bottom))[1] - NOTE_GAP_IN / fig_h,
    textwrap.fill(note, NOTE_WRAP_CHARS),
    ha="left",
    va="top",
    fontsize=NOTE_FONTSIZE,
)

with plt.rc_context({"svg.hashsalt": SVG_HASHSALT, "svg.fonttype": "path"}):
    fig.savefig(svg_path, format="svg", bbox_inches="tight", metadata=SVG_METADATA)
plt.close(fig)

print("Done.")
