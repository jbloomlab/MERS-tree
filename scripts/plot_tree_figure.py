"""Plot a paper-style figure: a tree with zoomed outbreaks plus tables of mutation counts.

Panel a (left) is the full tree (branch lengths are divergence, pointing right) with
branches colored by a branch classification (``human`` or ``h2h``) and tips colored by
host (``human`` or ``camel``). The reference strain (EMC/2012) is labeled. To the right
are zoomed views of the clade spanned by each outbreak (the smallest clade containing
all sequences annotated as that outbreak; tips inside it are not marked separately)
plus the closest non-human strain (the camel tip closest in the tree to the clade, in an
extra row beside it), with spike amino-acid mutations labeled on the branches.

Panels b and c (right) are tables of mutation counts read from the summary statistics
written by ``analyze_mutations.py``: panel b gives the nonsynonymous and synonymous
spike mutations on the branches of the plotted tree (positive vs. negative branch class)
with the odds ratio and Fisher exact P-value, and panel c gives the same counts for
spike and for all other genes on the full-genome tree, with the one-sided P-value that
the odds ratio is higher in spike.

Panel d, under the tables of panels b and c, shows the distribution of the effects of the spike
amino-acid mutations in deep mutational scanning on each phenotype (e.g., cDPP4 binding,
antibody escape) as histograms: a column of facets per phenotype and a row per branch
class (positive class on top, negative below, named in colored strips to the right), with
a shared y axis (the fraction of the mutations of that class) and a thick black line at
each median. Each occurrence of a mutation counts, so a mutation on several branches is
counted several times. The number of mutations and the Mann-Whitney P-value (computed in
``analyze_mutations.py``) are shown.

Panels e and f are drawn only if the branch class has ``experimental_panels`` (their data are the
same for every branch class, so only one of the figures needs them); otherwise the figure ends
after panels a-d.

Panel e, at the very bottom, summarizes the neutralization curves fit by
``fit_neutralization_curves.py``: a column of facets per assay (titled by the assay, with the
x axis in the concentration units of the assay) and a row per strain, with one point per
strain at the IC50 of the fit to the mean over replicates (log axis; the labels at the left
are the strain name and its spike mutations, and for the DPP4 assays 1 / IC50 is plotted). First is the reference strain (black), then the
camel strain at the root of the outbreaks (blue, shown once because the camel strains of the
outbreaks have the same spike), then the human strains of each outbreak (one color, a
different shape for each outbreak); a key below the facets names the shapes. An IC50 beyond the concentrations tested is drawn at the limit with an
arrow pointing in the direction of the true IC50. A note says which camel strains are the
same. The strains, their outbreaks and their hosts are those of the ``label_strains`` TSV
(columns ``strain``, ``experimental_group`` and ``host``) in the sets of the ``neutcurve``
config.

Panel f, to the right of panel e, plots the full curves of the binding of hDPP4 to the spikes of
some of those strains on the surface of cells, fit by ``fit_binding_curves.py``: for each strain the
points that were measured (no control with no hDPP4) and the Hill curve of the fit, as the fraction
binding versus the concentration of hDPP4 on a log axis. Each strain has the shape it has in panel e
(the reference strain is black and the human strains are lighter and darker shades of the
human color), and a legend
below the plot names the strains and their mutations.

The strains listed in the ``label_strains`` TSV (columns ``accession`` and ``strain``)
are labeled by strain name: in the zoomed panel if the strain is shown there (in one of
the zoomed clades, or as the closest non-human strain, which must be listed), otherwise
in the full tree (with a ring around the tip).

Identical sequences are collapsed into a single plotted tip whose circle area is
proportional to the number of sequences; if the sequences are from both hosts the circle
is a pie colored by the proportion that are human and camel. Sequences are identical
if they are connected by branches without nucleotide mutations (the definition of
identical-sequence clusters used by ``classify_h2h_branches.py``).

The tree is read from the exported Auspice JSON using ``baltic``. The script raises an
error if any tip has a host other than ``human`` or ``camel``, if a mutated branch lacks
the expected branch-class label, or if the configuration does not match the tree.

The SVG is reproducible: the figure has a fixed size and layout, text is stored as
outlined paths, the SVG hash salt is fixed, and no creation date is embedded.

Called by Snakemake rule ``plot_tree_figure``.
"""

import json
import math
import random
import sys
import textwrap

import baltic as bt
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import ConnectionPatch, Rectangle
from matplotlib.path import Path
from neutcurve.hillcurve import HillCurve

# ---------------------------------------------------------------------------
# Snakemake interface
# ---------------------------------------------------------------------------
json_path = snakemake.input.auspice_json
label_strains_path = snakemake.input.label_strains
spike_stats_path = snakemake.input.spike_stats
genome_stats_path = snakemake.input.genome_stats
ic50s_path = snakemake.input.ic50s
binding_fits_path = snakemake.input.binding_fits
binding_points_path = snakemake.input.binding_points
out_svg = snakemake.output.svg
log_path = snakemake.log[0]
branch_type = snakemake.wildcards.branch_type
fig_cfg = snakemake.params.figure
neutcurve_cfg = snakemake.params.neutcurve
binding_cfg = snakemake.params.binding
branch_cfg = snakemake.params.branch_class
show_experiments = branch_cfg["experimental_panels"]  # draw panels e and f
if not isinstance(show_experiments, bool):
    raise ValueError("experimental_panels of the branch class must be true or false")
spike_gene_name = snakemake.params.spike_gene_name

sys.stdout = sys.stderr = open(log_path, "w")

# ---------------------------------------------------------------------------
# Reproducibility settings: fixed seeds, outlined text, fixed SVG hash salt
# ---------------------------------------------------------------------------
random.seed(0)
np.random.seed(0)
plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans"],
        "font.size": 7,
        "svg.fonttype": "path",
        "svg.hashsalt": "MERS-tree",
    }
)

# fixed SVG metadata: no creation date, and a fixed Creator so that the matplotlib
# version is not written into the file (it would change the SVG on every upgrade)
SVG_METADATA = {"Date": None, "Creator": "matplotlib"}

HOSTS = ("human", "camel")  # the only allowed tip hosts
TIP_COLORS = fig_cfg["tip_colors"]
if set(TIP_COLORS) != set(HOSTS):
    raise ValueError(f"tip_colors must have keys {HOSTS}, got {list(TIP_COLORS)}")
POS_COLOR = branch_cfg["positive"]["color"]
NEG_COLOR = branch_cfg["negative"]["color"]
# marker area (in points^2) for a tip representing a single sequence; a tip representing
# n identical sequences has n times this area
MAIN_AREA = 3.0  # in the full tree
ZOOM_AREA = 8.0  # in the zoomed panels
MAIN_BRANCH_WIDTH = 0.45  # branch line width (points) in the full tree
ZOOM_BRANCH_WIDTH = 0.8  # in the zoomed panels
# font sizes (points)
MAIN_LABEL_SIZE = 7.0  # strain labels in the full tree
ZOOM_LABEL_SIZE = 6.0  # strain labels in the zoomed panels
MUTATION_LABEL_SIZE = 5.5  # spike mutation labels in the zoomed panels
SCALE_BAR_SIZE = 6.5  # scale bar labels
TITLE_SIZE = 8.0  # titles of the zoomed panels and headings in the legend
LEGEND_SIZE = 7.0  # text in the legend
LEGEND_BG = "#F7F7F7"  # very light background of the legend box
LEGEND_EDGE = "#C4C4C4"  # frame of the legend box
ZOOM_BOTTOM_ROWS = 2.4  # rows of space below the tips of a zoomed panel (scale bar)
ZOOM_EXTRA_GAP_ROWS = 0.5  # extra rows between a clade and the closest non-human strain
BAR_GAP_PT = (
    3.0  # space (points) between the lowest circle and the scale bar (full tree)
)
BAR_LABEL_GAP_PT = 3.0  # and between a scale bar and its label
# vertical layout of the right column (points): the legend, the gap between the legend
# and the first zoomed panel, and the gap between zoomed panels; the zoomed panels share
# the remaining height in proportion to their number of rows
LEGEND_PT = 100.0
LEGEND_GAP_PT = 32.0
ZOOM_GAP_PT = 26.0
# widths of the full tree and of the column with the legend and zoomed panels in panel a
# (the tree was 1.2 when panel a was 7.5 in wide; 1.08 keeps the zoomed panels the same width
# when panel a is 7.09 in wide)
TREE_WIDTH_RATIO = 1.08
GRID = {"left": 0.02, "right": 0.98, "bottom": 0.015, "top": 0.972}  # of panel a
# tables (panels b and c): sizes in points, positions in inches
LETTER_SIZE = 14.0  # bold panel letters
LETTER_X_IN = 0.03  # left edge of the letter of panel a
TABLE_TOP = 0.992  # top of the panel letters and tables (fraction of figure height)
TABLES_LEFT_GAP_IN = 0.25  # between panel a and the tables
TABLES_RIGHT_MARGIN_IN = 0.1
TABLE_TITLE_SIZE = 9.5
TABLE_SIZE = 8.5  # table text
TABLE_NOTE_SIZE = 7.5  # odds ratio notes and the notes of panel e
TABLE_ROW_PT = 14.0  # height of a table row
TABLE_NOTE_LINE_PT = 9.8  # line spacing of the odds ratio notes
TABLE_COL_PT = 64.0  # width of each of the two count columns
TABLE_GAP_PT = 24.0  # minimum gap between the panels b, c and d
LETTER_INDENT_PT = 19.0  # titles start to the right of the panel letters
ROW_INDENT_PT = 8.0
NOTE_COLOR = "#555555"
RULE_COLOR = "#333333"
# panel d (under panels b and c) with the distributions of mutation effects: sizes in
# points, positions in inches
EFFECT_N_BINS = 30  # approximate number of histogram bins across the range of effects
EFFECT_TICK_SIZE = 7.5
EFFECT_LABEL_SIZE = 8.5  # axis labels and the names of the branch classes
EFFECT_TITLE_SIZE = 8.0  # titles of the phenotypes (bold)
EFFECT_STRIP_SIZE = 7.5  # names of the branch classes in the strips (bold)
EFFECT_TEXT_SIZE = 7.5  # n and the P-values
MEDIAN_LINE_WIDTH = 2.2  # thick black line at the median
EFFECT_XLABEL = "mutation effect measured in deep mutational scanning"
EFFECT_YLABEL = "fraction of mutations"
EFFECTS_LEFT_IN = 0.5  # space left of the facets (y label and tick labels)
EFFECTS_GAP_IN = 0.15  # between the two columns of facets
EFFECTS_ROW_GAP_IN = 0.06  # between the two rows of facets
EFFECTS_STRIP_IN = 0.22  # width of the colored strips naming the branch classes
EFFECTS_STRIP_GAP_IN = 0.04  # between the facets and those strips
EFFECTS_HEADING_GAP_IN = 0.1  # least space between the headings of adjacent columns
EFFECTS_TOP_PAD_IN = (
    0.65  # space above the facets (titles of two lines, P-values of two lines)
)
EFFECTS_BOTTOM_IN = 0.41  # space below the facets (tick labels, x label)
EFFECTS_YLABEL_X_IN = 0.1  # center of the y label from the left edge of panel d
EFFECT_Y_HEADROOM = 1.04  # top of the y axis as a multiple of the highest bar
EFFECTS_XLABEL_Y_IN = 0.02  # bottom of the x label above the bottom of panel d

# panel e (IC50s of the neutralization curves)
IC50_REFERENCE_COLOR = (
    "black"  # the colors of the camel and human strains are TIP_COLORS
)
IC50_MARKERS = {
    "reference": "o",
    "camel": "s",
    "human": [
        "^",
        "v",
    ],  # a shape for the human strains of each outbreak, in order of the sets
}
IC50_CAMEL_LABEL = (
    "camel strain outbreak root"  # the camel strain is shown once for all outbreaks
)
IC50_MARKER_SIZE = 6.75  # points
IC50_LABEL_SIZE = 7.0  # strain names and the names of the groups of strains
IC50_YPAD_ROWS = 0.7  # space above the first and below the last row
IC50_XPAD_FRAC = 0.05  # space beside the lowest and highest IC50 (fraction of their range on the log axis)
IC50_ARROW_PT = 11.0  # length of the arrows from the center of the point
IC50_ARROW_MARGIN_PT = (
    3.0  # least space between the tip of an arrow and the edge of the facet
)
IC50_TICK_TIERS = [
    (1,),
    (2, 5),
    (3, 4, 6, 8),
    (1.5, 2.5, 7, 9, 1.2),
]  # mantissas of labeled ticks
IC50_TICKS_MIN = 3  # tiers of ticks are added until there are at least this many
IC50_TICK_GAP_IN = 0.08  # least space between the labels of adjacent ticks
IC50_FACET_WIDTH_IN = 1.5
IC50_LEFT_PAD_IN = 0.1  # left of the strain names
IC50_LABEL_PAD_IN = 0.12  # between the strain names and the facets (including ticks)
IC50_GAP_IN = 0.1  # between the columns of facets
IC50_RIGHT_MARGIN_IN = 0.1
IC50_TOP_PAD_IN = (
    0.562  # space above the facets (margin, title of the panel, titles of the facets)
)
IC50_BOTTOM_IN = 0.85  # space below the facets (tick labels, x labels and the note)
IC50_KEY_GAP_IN = 0.08  # between the lowest x label and the key to the shapes
IC50_NOTE_GAP_IN = 0.06  # between the key and the note
IC50_REFERENCE_KEY_LABEL = "reference strain"  # name of the reference strain in the key
IC50_CAMEL_LINE_COLOR = (
    "gray"  # dotted line at the value of the camel strain in each facet
)
IC50_CAMEL_LINE_WIDTH = 0.6
IC50_NOTE_WRAP_CHARS = 120  # the note is wrapped to this many characters per line
IC50_TOP_MARGIN_IN = (
    0.14  # space above the title and the letter e (between panels a and e)
)
IC50_TITLE_GAP_IN = 0.03  # between the title and the highest facet title
IC50_TITLE = "Characterization of spikes from key strains by pseudovirus neutralization"  # title of panel e

# panel f (binding curves of hDPP4 to cell-surface spikes), right of panel e in the same row
BIND_GAP_IN = 0.2  # between panel e (its right edge) and the letter f
BIND_LEFT_IN = 0.55  # from the letter f to the axes (y label and tick labels)
BIND_MIN_AXES_IN = 2.0  # the script raises if the axes would be narrower
BIND_MARKER_SIZE = 5.5  # points
BIND_LINE_WIDTH = 1.1  # fitted curves
BIND_N_CURVE = 200  # points of each fitted curve
BIND_YPAD = 0.05  # y limits are -BIND_YPAD to 1 + BIND_YPAD
BIND_LETTER_GAP_IN = 0.05  # least space between the letter f and the title
BIND_TITLE_DROP_IN = 0.07  # the top of the plot and the title are this far below the top of the facet titles of panel e (so the title is slightly below the letter f)
BIND_BOTTOM_MARGIN_IN = (
    0.02  # between the bottom of the legend and the bottom of the figure
)
BIND_MIN_AXES_HEIGHT_IN = 1.5  # the script raises if the axes would be shorter
BIND_LEGEND_SPACING = (
    0.9  # vertical space between the entries of the legend (fraction of the font size)
)


# ---------------------------------------------------------------------------
# Tree helpers
# ---------------------------------------------------------------------------
def descendants(branch):
    """List of ``branch`` and all of its descendant branches."""
    out, stack = [], [branch]
    while stack:
        k = stack.pop()
        out.append(k)
        if k.is_node():
            stack.extend(k.children)
    return out


def get_tip_hosts(tree):
    """Dict of tip name to host; raise if any tip is not human or camel."""
    hosts, bad = {}, {}
    for leaf in tree.get_external():
        host = leaf.traits.get("host")
        hosts[leaf.name] = host
        if host not in HOSTS:
            bad[leaf.name] = host
    if bad:
        raise ValueError(
            f"{len(bad)} tip(s) have a host that is not one of {HOSTS}: {bad}. "
            "Fix the host (see the `host_overrides` config) so figures can label "
            "every tip as human or camel."
        )
    return hosts


def n_nt_muts(branch):
    return len(
        branch.traits.get("branch_attrs", {}).get("mutations", {}).get("nuc", [])
    )


def spike_muts(branch):
    return (
        branch.traits.get("branch_attrs", {})
        .get("mutations", {})
        .get(spike_gene_name, [])
    )


def classify_branches(tree, hosts):
    """Dict of branch name to True if the branch is in the positive class.

    For ``human``, a branch is positive if all tips below it are human (the same
    definition as ``classify_human_branches.py``), which is defined for every branch;
    this is validated against the branch labels. For ``h2h``, the branch label gives
    the class; branches without mutations are unlabeled and counted as negative.
    """
    label_key = branch_cfg["label_key"]
    pos = branch_cfg["positive"]["value"]
    neg = branch_cfg["negative"]["value"]

    all_human = {}
    for k in reversed(descendants(tree.root)):  # children before parents
        if k.is_leaf():
            all_human[k.name] = hosts[k.name] == "human"
        else:
            all_human[k.name] = all(all_human[c.name] for c in k.children)

    is_pos = {}
    for k in tree.Objects:
        if k is tree.root:
            is_pos[k.name] = False
            continue
        label = k.traits.get("branch_attrs", {}).get("labels", {}).get(label_key)
        if n_nt_muts(k) > 0:
            if label not in (pos, neg):
                raise ValueError(
                    f"Mutated branch {k.name!r} has {label_key!r} label {label!r}, "
                    f"expected {pos!r} or {neg!r}"
                )
        if branch_type == "human":
            computed = all_human[k.name]
            if label is not None and (label == pos) != computed:
                raise ValueError(
                    f"Branch {k.name!r}: label {label!r} disagrees with tip hosts "
                    f"(all descendant tips human: {computed})"
                )
            is_pos[k.name] = computed
        else:
            is_pos[k.name] = label == pos
    return is_pos


def nice_length(target):
    """Largest 1, 2, or 5 times a power of ten that is <= target."""
    exponent = math.floor(math.log10(target))
    for mult in (5, 2, 1):
        if mult * 10.0**exponent <= target:
            return mult * 10.0**exponent
    raise ValueError(f"Could not get nice length for {target}")


def pt_per_unit_y(fig, ax):
    """Points per data unit along y for an axes whose y limits are set."""
    y_lo, y_hi = ax.get_ylim()
    return ax.get_position().height * fig.get_figheight() * 72 / (y_hi - y_lo)


def text_height_pt(fig, text, size):
    """Height in points of a line of text at the given font size."""
    t = fig.text(0, 0, text, fontsize=size)
    height = t.get_window_extent(fig.canvas.get_renderer()).height * 72 / fig.dpi
    t.remove()
    return height


def text_width_in(fig, text, size, weight="normal"):
    """Width in inches of a line of text at the given font size."""
    t = fig.text(0, 0, text, fontsize=size, fontweight=weight)
    width = t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi
    t.remove()
    return width


def add_scale_bar(fig, ax, x_center, y, width):
    """Draw a divergence scale bar centered at ``x_center`` at height ``y`` (data coords).

    The y limits of ``ax`` must already be set. Returns the y (data coords) of the
    bottom of the label under the bar.
    """
    length = nice_length(0.25 * width)
    label = f"{length:g} subs/site"
    pt_per_unit = pt_per_unit_y(fig, ax)
    ax.plot(
        [x_center - length / 2, x_center + length / 2],
        [y, y],
        color="black",
        lw=0.6,
        solid_capstyle="butt",
    )
    ax.text(
        x_center,
        y - BAR_LABEL_GAP_PT / pt_per_unit,
        label,
        ha="center",
        va="top",
        fontsize=SCALE_BAR_SIZE,
    )
    return y - (BAR_LABEL_GAP_PT + text_height_pt(fig, label, SCALE_BAR_SIZE)) / (
        pt_per_unit
    )


def read_strain_labels(path, tip_names, ref_accession, ref_label):
    """Dict of accession to the label of each strain to label; raise on bad input."""
    df = pd.read_csv(path, sep="\t")
    for col in ("accession", "strain"):
        if col not in df.columns:
            raise ValueError(f"{path} lacks a {col!r} column; has {list(df.columns)}")
    if df["strain"].isnull().any() or df["accession"].duplicated().any():
        raise ValueError(f"{path} has missing strain names or duplicate accessions")
    missing = [a for a in df["accession"] if a not in tip_names]
    if missing:
        raise ValueError(
            f"{len(missing)} strain(s) to label in {path} are not tips of the tree: "
            f"{missing}"
        )
    labels = dict(zip(df["accession"], df["strain"]))
    labels[ref_accession] = ref_label  # the label configured for the reference strain
    return labels


def collapse_identical_tips(tree, hosts, labels, ref_name):
    """Collapse tips with identical sequences; return reduced tree and tip info.

    Tips are identical if they are in the same connected component of the tree when
    only branches without nucleotide mutations are kept (as in
    ``classify_h2h_branches.py``). One tip per group is kept (a strain to label if the
    group has one, preferring the reference strain). The returned dict maps each kept tip
    name to its number of sequences (``n``), how many are ``human`` and ``camel``, and
    the ``label`` of the strains in the group that are labeled (or ``None``). The
    reduced tree keeps the row order of the full tree.
    """
    parent = {k.name: k.name for k in tree.Objects}
    if len(parent) != len(tree.Objects):
        raise ValueError("Branch names in the tree are not unique")

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for k in tree.Objects:
        if k is not tree.root and n_nt_muts(k) == 0:
            parent[find(k.name)] = find(k.parent.name)

    groups = {}
    for leaf in tree.get_external():
        groups.setdefault(find(leaf.name), []).append(leaf)

    kept, info = [], {}
    for group in groups.values():
        spread = max(k.height for k in group) - min(k.height for k in group)
        if spread > 1e-9:
            raise ValueError(
                f"Tips in an identical-sequence group differ in divergence by "
                f"{spread}: {[k.name for k in group]}"
            )
        labeled = sorted(
            (k for k in group if k.name in labels),
            key=lambda k: (k.name != ref_name, -k.y),
        )
        rep_leaf = labeled[0] if labeled else max(group, key=lambda k: k.y)
        kept.append(rep_leaf)
        counts = {host: sum(hosts[k.name] == host for k in group) for host in HOSTS}
        label = " / ".join(labels[k.name] for k in labeled) if labeled else None
        info[rep_leaf.name] = {"n": len(group), "label": label, **counts}
    assert sum(v["n"] for v in info.values()) == len(tree.get_external())

    orig_y = {k.name: k.y for k in tree.get_external()}
    reduced = tree.reduce_tree(kept)
    # reduce_tree orders branches of equal height by memory address, which would change
    # the drawing order (and so the SVG) from run to run; use the full tree's order
    rank = {k.name: i for i, k in enumerate(tree.Objects)}
    reduced.Objects.sort(key=lambda k: rank[k.name])
    # reduce_tree reorders children, so restore the row order of the full tree
    reduced.sort_branches(
        sortFxn=lambda k: (
            -orig_y[k.name] if k.is_leaf() else -max(orig_y[n] for n in k.leaves)
        )
    )
    assert len(reduced.get_external()) == len(kept)
    return reduced, info


def closest_nonhuman_tip(tree, info, clade_root, title):
    """Plotted tip with a non-human sequence closest to a clade, and its path from the clade.

    Candidates are the plotted tips outside the clade whose identical-sequence group has a
    camel sequence; the distance is the path length through the tree from the clade root to
    the tip. Returns the tip and the list of branches on the path from the parent of the
    clade root (the start of the zoomed panel) down to the tip. Raises if there is no
    candidate, if the closest is tied between several plotted tips, if the tip does not
    branch off at the parent of the clade root (the zoomed panel starts there), or if the
    tip has no label (every labeled strain comes from the strains to label, so a strain
    that is shown has to be listed there).
    """
    clade_names = {k.name for k in descendants(clade_root)}
    ancestors = {}  # name -> node, for the ancestors of the clade root
    k = clade_root
    while k is not tree.root:
        k = k.parent
        ancestors[k.name] = k
    candidates = []
    for tip in tree.get_external():
        if tip.name in clade_names or not info[tip.name]["camel"]:
            continue
        k = tip
        while k.name not in ancestors:
            k = k.parent
        candidates.append((clade_root.height + tip.height - 2 * k.height, tip, k))
    if not candidates:
        raise ValueError(f"{title}: no non-human tip outside the clade")
    candidates.sort(key=lambda c: (c[0], c[1].name))
    dist, tip, lca = candidates[0]
    tied = [c[1].name for c in candidates if c[0] - dist < 1e-9]
    if len(tied) > 1:
        raise ValueError(
            f"{title}: the non-human tips {tied} are equally close to the clade "
            f"(distance {dist:.6f}), so the one to show is ambiguous"
        )
    if lca is not clade_root.parent:
        raise ValueError(
            f"{title}: the closest non-human tip {tip.name!r} branches off above the "
            f"parent of the clade root, which the zoomed panel does not draw"
        )
    if not info[tip.name]["label"]:
        raise ValueError(
            f"{title}: the closest non-human strain {tip.name!r} is not one of the "
            "strains to label; add it to the strains for experimental validation "
            "(the `label_strains_tsv` in the config)"
        )
    path = []
    k = tip
    while k is not lca:
        path.append(k)
        k = k.parent
    next_dist = f"; the next is {candidates[1][0]:.6f}" if len(candidates) > 1 else ""
    print(
        f"  {title}: closest non-human tip {tip.name} ({info[tip.name]['label']}; "
        f"{info[tip.name]['n']} sequence(s)) is {dist:.6f} from the clade root{next_dist}"
    )
    return tip, path[::-1]


def wedge(frac_start, frac_end):
    """Marker path of a pie slice, and the scale correction for ``scatter``.

    The slice runs clockwise from the top between the two fractions of the full circle.
    Matplotlib scales a custom marker so that its largest coordinate is the marker
    size, so multiply the area by ``scale**2`` to get the area of a full circle.
    """
    n = max(4, math.ceil(60 * (frac_end - frac_start)))
    theta = math.pi / 2 - 2 * math.pi * np.linspace(frac_start, frac_end, n + 1)
    verts = [(0.0, 0.0)] + [(float(math.cos(t)), float(math.sin(t))) for t in theta]
    verts.append((0.0, 0.0))
    codes = [Path.MOVETO] + [Path.LINETO] * (n + 1) + [Path.CLOSEPOLY]
    return Path(verts, codes), float(np.abs(np.array(verts)).max())


def draw_pie(ax, x, y, area, frac_human, zorder=3):
    """Circle of the given area colored by the fraction human and camel."""
    for host, (start, end) in (
        ("human", (0.0, frac_human)),
        ("camel", (frac_human, 1.0)),
    ):
        path, scale = wedge(start, end)
        ax.scatter(
            [x],
            [y],
            s=area * scale**2,
            marker=path,
            c=TIP_COLORS[host],
            linewidths=0,
            zorder=zorder,
        )


def scatter_tips(ax, xs, ys, infos, area_per_seq, zorder=3):
    """Circles for tips with area proportional to the number of sequences.

    Tips whose sequences are all one host are colored by that host; tips with sequences
    from both hosts are pies.
    """
    for host in HOSTS:
        sel = [i for i, inf in enumerate(infos) if inf[host] == inf["n"]]
        if sel:
            ax.scatter(
                [xs[i] for i in sel],
                [ys[i] for i in sel],
                s=[area_per_seq * infos[i]["n"] for i in sel],
                c=TIP_COLORS[host],
                linewidths=0,
                zorder=zorder,
            )
    for i, inf in enumerate(infos):
        if inf["human"] and inf["camel"]:
            draw_pie(
                ax,
                xs[i],
                ys[i],
                area_per_seq * inf["n"],
                inf["human"] / inf["n"],
                zorder,
            )


def key_sizes(max_n):
    """Up to three sequence counts to show in the circle-area key."""
    candidates = [n for n in (1, 2, 5, 10, 20, 50, 100, 200) if n <= max_n]
    if len(candidates) <= 3:
        return candidates
    return [candidates[0], candidates[len(candidates) // 2], candidates[-1]]


# ---------------------------------------------------------------------------
# Panels
# ---------------------------------------------------------------------------
def label_main_tips(fig, ax, tree, info, names):
    """Ring the given tips and label them to the right of the tree.

    Each label is placed in the empty space to the right of the tips in its band of
    rows, joined to its tip by a horizontal leader line; labels are moved apart
    vertically if they are too close.
    """
    y_lo, y_hi = ax.get_ylim()
    pt_per_row = ax.get_position().height * fig.get_figheight() * 72 / (y_hi - y_lo)
    x_per_pt = (ax.get_xlim()[1] - ax.get_xlim()[0]) / (
        ax.get_position().width * fig.get_figwidth() * 72
    )
    leaves = tree.get_external()
    nodes = {k.name: k for k in tree.Objects}
    half_band = 0.7 * MAIN_LABEL_SIZE / pt_per_row  # rows
    prev_y = None
    for name in sorted(names, key=lambda n: -nodes[n].y):
        tip = nodes[name]
        diameter = math.sqrt(MAIN_AREA * info[name]["n"])
        ax.scatter(
            [tip.height],
            [tip.y],
            s=max(14.0, (diameter + 2.5) ** 2),
            facecolors="none",
            edgecolors="black",
            linewidths=0.5,
            zorder=4,
        )
        label_y = tip.y
        if prev_y is not None:
            label_y = min(label_y, prev_y - 2 * half_band)
        prev_y = label_y
        # start the label right of every tip in the band of rows it covers
        x_text = max(
            k.height + 0.5 * math.sqrt(MAIN_AREA * info[k.name]["n"]) * x_per_pt
            for k in leaves
            if abs(k.y - label_y) <= half_band + 1
        )
        x_text = max(x_text, tip.height) + 3 * x_per_pt
        ax.annotate(
            info[name]["label"],
            xy=(tip.height, tip.y),
            xytext=(x_text, label_y),
            fontsize=MAIN_LABEL_SIZE,
            va="center",
            ha="left",
            bbox={"facecolor": "white", "alpha": 0.8, "pad": 0.4, "edgecolor": "none"},
            arrowprops={
                "arrowstyle": "-",
                "lw": 0.7,
                "linestyle": (0, (1, 1.5)),  # dotted, so leaders differ from branches
                "shrinkA": 0,
                "shrinkB": 0.5 * (diameter + 2.5),
            },
            zorder=5,
        )


def plot_main_tree(fig, ax, tree, is_pos, info, label_names):
    """Full tree with colored branches and tips, and labeled strains."""
    tree.plot_tree(
        ax,
        colourFxn=lambda k: POS_COLOR if is_pos[k.name] else NEG_COLOR,
        width=MAIN_BRANCH_WIDTH,
        autoSort=False,
        recomputeCoordinates=False,
    )
    leaves = tree.get_external()
    scatter_tips(
        ax,
        [k.height for k in leaves],
        [k.y for k in leaves],
        [info[k.name] for k in leaves],
        MAIN_AREA,
    )
    tree_height = max(k.height for k in leaves)
    ax.set_xlim(-0.0002, tree_height * 1.02)
    # make room below the lowest circle for the scale bar and its label; the points per
    # row depend on the lower limit, so iterate
    top = tree.ySpan + 1
    height_pt = ax.get_position().height * fig.get_figheight() * 72
    below_pt = (
        BAR_GAP_PT
        + BAR_LABEL_GAP_PT
        + text_height_pt(fig, "0.002 subs/site", SCALE_BAR_SIZE)
        + 1.0
    )
    ymin = 0.0
    for _ in range(50):
        pt_per_row = height_pt / (top - ymin)
        lowest = min(
            k.y - 0.5 * math.sqrt(MAIN_AREA * info[k.name]["n"]) / pt_per_row
            for k in leaves
        )
        ymin = lowest - below_pt / pt_per_row
    ax.set_ylim(ymin, top)
    label_main_tips(fig, ax, tree, info, label_names)
    pt_per_row = pt_per_unit_y(fig, ax)
    bar_y = lowest - BAR_GAP_PT / pt_per_row
    print(
        f"  Full tree: scale bar {(min(k.y for k in leaves) - bar_y) * pt_per_row:.1f} pt "
        f"below the lowest tip centre (lowest circle bottom "
        f"{(min(k.y for k in leaves) - lowest) * pt_per_row:.1f} pt)"
    )
    add_scale_bar(fig, ax, tree_height / 2, bar_y, tree_height)
    ax.axis("off")


def plot_zoom(
    fig,
    ax,
    tree,
    is_pos,
    info,
    clade_root,
    extra_tip,
    extra_path,
    n_seq,
    title,
    bar_gap_pt,
):
    """Zoomed view of a clade and of the closest non-human tip, with labels.

    The clade (with its stem, which starts at x=0 at the parent of the clade root) is
    drawn from the tree. ``extra_tip`` (the closest non-human tip, see
    ``closest_nonhuman_tip``; ``extra_path`` is the list of branches from the parent of the
    clade root to it) branches off the same parent. It gets a row next to the clade (above
    it if it is above the clade in the full tree, else below, with ``ZOOM_EXTRA_GAP_ROWS``
    of extra space so its label does not crowd the clade's labels), so the rows are evenly
    spaced even if other tips are between them in the full tree, and is drawn with its own
    lines: a vertical at x=0 to its row and then its branches. Spike mutations and strain
    names are labeled.

    Returns the rows (in the full tree) of the lowest and highest tips of the clade, the
    x of the start of the stem, and the top and bottom of the panel (title to scale bar).
    """
    clade = descendants(clade_root)
    clade_names = {k.name for k in clade}
    lca = clade_root.parent
    x0 = lca.height  # the stem leading into the clade starts at x=0

    def xfn(k):
        return k.height - x0

    tree.plot_tree(
        ax,
        targetFxn=lambda k: k.name in clade_names,
        xCoordinateFxn=xfn,
        colourFxn=lambda k: POS_COLOR if is_pos[k.name] else NEG_COLOR,
        width=ZOOM_BRANCH_WIDTH,
        autoSort=False,
        recomputeCoordinates=False,
    )
    clade_leaves = [k for k in clade if k.is_leaf()]
    clade_ys = [k.y for k in clade_leaves]
    if extra_tip.y > max(clade_ys):
        extra_y = max(clade_ys) + 1 + ZOOM_EXTRA_GAP_ROWS  # above the clade
    elif extra_tip.y < min(clade_ys):
        extra_y = min(clade_ys) - 1 - ZOOM_EXTRA_GAP_ROWS  # below it
    else:
        raise ValueError(
            f"{title}: tip {extra_tip.name!r} is within the rows of the clade"
        )
    # the vertical at the start of the stem joins the clade and the extra tip (as in
    # baltic, a node's vertical has the color of the branch leading to the node), then the
    # branches from there to the extra tip
    ax.plot(
        [0, 0],
        [clade_root.y, extra_y],
        color=POS_COLOR if is_pos[lca.name] else NEG_COLOR,
        lw=ZOOM_BRANCH_WIDTH,
        solid_capstyle="projecting",
        zorder=1,
    )
    parent = lca
    for k in extra_path:
        ax.plot(
            [xfn(parent), xfn(k)],
            [extra_y, extra_y],
            color=POS_COLOR if is_pos[k.name] else NEG_COLOR,
            lw=ZOOM_BRANCH_WIDTH,
            solid_capstyle="projecting",
            zorder=1,
        )
        parent = k
    leaves = clade_leaves + [extra_tip]  # the tips shown
    tip_y = {k.name: k.y for k in clade_leaves}
    tip_y[extra_tip.name] = extra_y
    scatter_tips(
        ax,
        [xfn(k) for k in leaves],
        [tip_y[k.name] for k in leaves],
        [info[k.name] for k in leaves],
        ZOOM_AREA,
    )
    ys = list(tip_y.values())
    width = max(xfn(k) for k in leaves)
    ymin, ymax = min(ys) - 0.5, max(ys) + 0.5
    # strain labels go to the right of the tips, so make room for the longest;
    # x_per_pt (data units per point along x) depends on the limits, so iterate
    axes_width_pt = ax.get_position().width * fig.get_figwidth() * 72
    renderer = fig.canvas.get_renderer()
    label_text = {}
    for k in leaves:
        if info[k.name]["label"]:
            text = ax.text(0, 0, info[k.name]["label"], fontsize=ZOOM_LABEL_SIZE)
            label_text[k.name] = text.get_window_extent(renderer).width * 72 / fig.dpi
            text.remove()
    x_left, x_right = -0.00005, width * 1.03
    for _ in range(50):
        x_per_pt = (x_right - x_left) / axes_width_pt
        needed = [
            xfn(k)
            + (0.5 * math.sqrt(ZOOM_AREA * info[k.name]["n"]) + 2 + label_text[k.name])
            * x_per_pt
            for k in leaves
            if k.name in label_text
        ]
        x_right = max([width * 1.03] + needed)
    ax.set_xlim(x_left, x_right)
    ax.set_ylim(ymin - ZOOM_BOTTOM_ROWS, ymax)  # room below for the scale bar
    pt_per_row = pt_per_unit_y(fig, ax)
    lowest = min(
        tip_y[k.name] - 0.5 * math.sqrt(ZOOM_AREA * info[k.name]["n"]) / pt_per_row
        for k in leaves
    )
    bar_y = lowest - bar_gap_pt / pt_per_row
    print(
        f"  {title}: scale bar {(min(ys) - bar_y) * pt_per_row:.1f} pt below the "
        f"lowest tip centre (1.5 rows = {1.5 * pt_per_row:.1f} pt; lowest circle bottom "
        f"{(min(ys) - lowest) * pt_per_row:.1f} pt)"
    )
    bar_bottom = add_scale_bar(fig, ax, width / 2, bar_y, width)
    if bar_bottom < ax.get_ylim()[0]:
        raise ValueError(
            f"Scale bar label of the {title!r} panel does not fit below the tree; "
            "increase ZOOM_BOTTOM_ROWS"
        )
    x_per_pt = (x_right - x_left) / axes_width_pt
    for k in leaves:
        if k.name in label_text:
            ax.text(
                xfn(k)
                + (0.5 * math.sqrt(ZOOM_AREA * info[k.name]["n"]) + 2) * x_per_pt,
                tip_y[k.name],
                info[k.name]["label"],
                ha="left",
                va="center",
                fontsize=ZOOM_LABEL_SIZE,
                zorder=4,
            )
    # spike amino-acid mutations on branches (of the clade and on the way to the extra tip);
    # labels of tips are moved left of the circle
    for k, y in [(k, k.y) for k in clade] + [(k, extra_y) for k in extra_path]:
        muts = spike_muts(k)
        if muts and k is not tree.root:
            gap_pt = 1.0
            if k.is_leaf():
                gap_pt += 0.5 * math.sqrt(ZOOM_AREA * info[k.name]["n"])
            ax.text(
                xfn(k) - gap_pt * x_per_pt,
                y + 0.25,
                ", ".join(muts),
                ha="right",
                va="bottom",
                fontsize=MUTATION_LABEL_SIZE,
                zorder=4,
            )
    title_pad_pt = 5
    title_text = ax.set_title(
        f"{title}: {n_seq} sequences",
        fontsize=TITLE_SIZE,
        loc="left",
        pad=title_pad_pt,
        linespacing=1.2,
    )
    ax.axis("off")
    title_height_pt = title_text.get_window_extent(renderer).height * 72 / fig.dpi
    panel_top = ymax + (title_pad_pt + title_height_pt) / pt_per_row
    # also return the span of the whole panel, from the top of the title to the bottom
    # of the scale bar label
    return min(clade_ys), max(clade_ys), x0, panel_top, bar_bottom


def add_zoom_links(
    fig,
    ax_main,
    ax_zoom,
    clade_x0,
    y_lo,
    y_hi,
    extra_y,
    panel_top,
    panel_bottom,
):
    """Highlight a clade and the extra tip in the main tree and connect them to the zoom.

    The clade (rows ``y_lo`` to ``y_hi``) and the extra tip (row ``extra_y``) are
    highlighted (as one band if the rows are adjacent, else the rows between them, which
    are not in the zoomed panel, stay unhighlighted). The lines run from the top and bottom
    edges of the highlights to the top of the panel's title and the bottom of its scale
    bar label.
    """
    x_right = ax_main.get_xlim()[1]
    if abs(extra_y - (y_hi + 1)) < 1e-6:
        bands = [(y_lo, extra_y)]
    elif abs(extra_y - (y_lo - 1)) < 1e-6:
        bands = [(extra_y, y_hi)]
    else:
        bands = [(y_lo, y_hi), (extra_y, extra_y)]
    for lo, hi in bands:
        ax_main.add_patch(
            Rectangle(
                (clade_x0, lo - 0.5),
                x_right - clade_x0,
                hi - lo + 1,
                facecolor="#BDBDBD",
                alpha=0.3,
                edgecolor="none",
                zorder=0,
            )
        )
    top, bottom = max(y_hi, extra_y), min(y_lo, extra_y)
    for y_main, y_zoom in ((top + 0.5, panel_top), (bottom - 0.5, panel_bottom)):
        fig.add_artist(
            ConnectionPatch(
                xyA=(x_right, y_main),
                coordsA=ax_main.transData,
                xyB=(0.0, y_zoom),  # x in axes fraction (left edge), y in data
                coordsB=ax_zoom.get_yaxis_transform(),
                color="#6E6E6E",
                lw=0.4,
            )
        )


def add_legend(ax, main_sizes, zoom_sizes):
    """Framed legend: tip and branch colors side by side, then the circle-area keys."""
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.add_patch(
        Rectangle(
            (0, 0),
            1,
            1,
            transform=ax.transAxes,
            facecolor=LEGEND_BG,
            edgecolor=LEGEND_EDGE,
            linewidth=0.6,
            clip_on=False,
            zorder=0,
        )
    )
    n_rows = 6
    row_y = [1.0 - (i + 0.5) / n_rows for i in range(n_rows)]
    left, right = 0.04, 0.36  # left edges of the tips and branches columns

    ax.text(left, row_y[0], "Tips", fontsize=TITLE_SIZE, va="center", ha="left")
    ax.text(right, row_y[0], "Branches", fontsize=TITLE_SIZE, va="center", ha="left")
    for y, host in zip(row_y[1:3], HOSTS):
        ax.scatter([left + 0.03], [y], s=22, c=TIP_COLORS[host], linewidths=0)
        ax.text(left + 0.09, y, host, fontsize=LEGEND_SIZE, va="center", ha="left")
    for y, (cfg, color) in zip(
        row_y[1:3],
        ((branch_cfg["positive"], POS_COLOR), (branch_cfg["negative"], NEG_COLOR)),
    ):
        ax.plot(
            [right, right + 0.07], [y, y], color=color, lw=1.8, solid_capstyle="butt"
        )
        ax.text(
            right + 0.095,
            y,
            cfg["legend"],
            fontsize=LEGEND_SIZE,
            va="center",
            ha="left",
        )

    ax.text(
        left,
        row_y[3],
        "Circle area = number of identical sequences",
        fontsize=TITLE_SIZE,
        va="center",
        ha="left",
    )
    for y, text, area_per_seq, sizes in (
        (row_y[4], "full tree", MAIN_AREA, main_sizes),
        (row_y[5], "zoomed panels", ZOOM_AREA, zoom_sizes),
    ):
        ax.text(left, y, text, fontsize=LEGEND_SIZE, va="center", ha="left")
        for j, n in enumerate(sizes):
            x = 0.46 + 0.18 * j
            ax.scatter([x], [y], s=area_per_seq * n, c="#6E6E6E", linewidths=0)
            ax.text(x + 0.045, y, str(n), fontsize=LEGEND_SIZE, va="center", ha="left")


# horizontal layout: panel a (the tree) has the width it had before the tables were added
FIG_WIDTH_IN = fig_cfg["width_in"]
TOP_HEIGHT_IN = fig_cfg["height_in"]  # panels a-d; the row of panels e and f is below
EFFECTS_HEIGHT_IN = fig_cfg["effects_height_in"]  # panel d, in the right column
IC50_HEIGHT_IN = (  # the row of panels e and f is only there if they are drawn
    fig_cfg["ic50_height_in"] if show_experiments else 0.0
)
FIG_HEIGHT_IN = TOP_HEIGHT_IN + IC50_HEIGHT_IN


def top_frac(frac):
    """Figure-height fraction of a position given as a fraction of panels a-d's height."""
    return (IC50_HEIGHT_IN + frac * TOP_HEIGHT_IN) / FIG_HEIGHT_IN


PANEL_A_IN = FIG_WIDTH_IN - fig_cfg["tables_width_in"]
if PANEL_A_IN <= 0:
    raise ValueError("figure.tables_width_in must be less than figure.width_in")
PANEL_A_FRAC = PANEL_A_IN / FIG_WIDTH_IN
TABLE_LEFT_IN = PANEL_A_IN + TABLES_LEFT_GAP_IN
TABLE_WIDTH_PT = (FIG_WIDTH_IN - TABLE_LEFT_IN - TABLES_RIGHT_MARGIN_IN) * 72


# ---------------------------------------------------------------------------
# Tables of mutation counts (panels b and c)
# ---------------------------------------------------------------------------
SUPERSCRIPTS = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def format_p(p, prefix="P = "):
    """P-value as text: two significant digits if >= 0.001, else like 5 × 10⁻⁶."""
    if not 0 < p <= 1:
        raise ValueError(f"P-value must be in (0, 1], got {p}")
    if p >= 0.001:
        return f"{prefix}{p:.2g}"
    exp = math.floor(math.log10(p))
    mantissa = round(p / 10**exp)
    if mantissa == 10:
        mantissa, exp = 1, exp + 1
    power = str(exp).translate(SUPERSCRIPTS)
    return f"{prefix}{mantissa} × 10{power}"


def capitalize(label):
    return label[0].upper() + label[1:]


def load_stats(path, groups, need_effects=False):
    """Read the summary statistics of ``analyze_mutations.py``; check the groups exist."""
    with open(path) as f:
        stats = json.load(f)
    for key in ("pos", "neg", "spike_only", "groups"):
        if key not in stats:
            raise ValueError(f"{path} has no {key!r}")
    missing = [g for g in groups if g not in stats["groups"]]
    if missing:
        raise ValueError(
            f"{path} has no groups {missing} (has {list(stats['groups'])})"
        )
    if len(groups) > 1 and "interaction" not in stats:
        raise ValueError(f"{path} has no interaction test")
    if need_effects:
        if not stats.get("effects"):
            raise ValueError(f"{path} has no mutation effects")
        for effect in stats["effects"]:
            for key in ("phenotype", "pos_values", "neg_values", "mw_p"):
                if key not in effect:
                    raise ValueError(f"{path}: effects entry has no {key!r}")
            if not effect["pos_values"] or not effect["neg_values"]:
                raise ValueError(
                    f"{path}: no {effect['phenotype']!r} effects for one of the branch "
                    "classes, so the distributions cannot be compared"
                )
    if stats["pos"] != branch_cfg["positive"]["value"]:
        raise ValueError(
            f"{path} is for positive class {stats['pos']!r}, but the figure uses "
            f"{branch_cfg['positive']['value']!r}"
        )
    for g in groups:
        counts = [
            stats["groups"][g][k] for k in ("pos_aa", "pos_syn", "neg_aa", "neg_syn")
        ]
        if min(counts) <= 0:
            raise ValueError(
                f"{path}: group {g!r} has a zero count {counts}; ratios undefined"
            )
    return stats


def count_block(name, group, pos_label, neg_label):
    """Rows of one 2 x 2 table (nonsynonymous and synonymous counts by branch class)."""
    g = group
    return {
        "name": name,
        "rows": [
            ("Nonsynonymous", [f"{g['pos_aa']:,}", f"{g['neg_aa']:,}"], False),
            ("Synonymous", [f"{g['pos_syn']:,}", f"{g['neg_syn']:,}"], False),
            (
                "Nonsyn : syn ratio",
                [f"{g['pos_ratio']:.2f}", f"{g['neg_ratio']:.2f}"],
                True,
            ),
        ],
        # the odds ratio, on two lines to keep the table narrow
        "note": [
            f"Odds ratio ({pos_label} ÷ {neg_label})",
            f"= {g['odds_ratio']:.2f} (95% CI {g['or_low']:.2f}–{g['or_high']:.2f})",
        ],
    }


def layout_table(width, letter, title, col_heads, blocks, result):
    """Lay out a table; returns (items, height) with y measured down from the top (pt).

    ``col_heads`` is a list of (label, color) for the two count columns, ``blocks``
    a list of ``count_block`` dicts, and ``result`` a list of (text, bold) lines for the
    shaded box at the bottom.
    """
    items = []

    def text(x, y, s, size, weight="normal", ha="left", va="top", color="black"):
        kwargs = {"fontsize": size, "fontweight": weight, "ha": ha, "va": va}
        items.append(("text", x, y, s, {**kwargs, "color": color}))

    def line(x0, x1, y, lw, color):
        items.append(("line", x0, x1, y, {"lw": lw, "color": color}))

    y = 0.0
    text(0, y, letter, LETTER_SIZE, "bold")
    text(LETTER_INDENT_PT, y + 1, title, TABLE_TITLE_SIZE, "bold")
    y += TABLE_TITLE_SIZE * 1.3

    centers = [width - (2 - i - 0.5) * TABLE_COL_PT for i in range(2)]
    for xc, (label, _) in zip(centers, col_heads):
        text(xc, y, label, TABLE_SIZE, "bold", ha="center")
    y += TABLE_SIZE * 1.3 + 3
    line(0, width, y, 0.8, RULE_COLOR)
    for xc, (_, color) in zip(centers, col_heads):
        line(xc - 0.42 * TABLE_COL_PT, xc + 0.42 * TABLE_COL_PT, y, 2.6, color)
    y += 4

    for i, block in enumerate(blocks):
        if i > 0:
            y += 4
        indent = 0
        if block["name"]:
            text(
                0, y + TABLE_ROW_PT / 2, block["name"], TABLE_SIZE, "bold", va="center"
            )
            y += TABLE_ROW_PT
            indent = ROW_INDENT_PT
        for label, values, strong in block["rows"]:
            if strong:
                line(indent, width, y, 0.4, "#999999")
            weight = "bold" if strong else "normal"
            text(indent, y + TABLE_ROW_PT / 2, label, TABLE_SIZE, weight, va="center")
            for xc, value in zip(centers, values):
                text(
                    xc,
                    y + TABLE_ROW_PT / 2,
                    value,
                    TABLE_SIZE,
                    weight,
                    "center",
                    "center",
                )
            y += TABLE_ROW_PT
        y += 2
        for note_line in block["note"]:
            text(indent, y, note_line, TABLE_NOTE_SIZE + 0.5, color=NOTE_COLOR)
            y += TABLE_NOTE_LINE_PT
        y += 2
    line(0, width, y, 0.8, RULE_COLOR)
    y += 6

    box_pad = 4.5
    line_pt = TABLE_SIZE * 1.4
    box_h = 2 * box_pad + len(result) * line_pt
    items.append(("rect", 0, y, width, box_h, {}))
    for j, (s, bold) in enumerate(result):
        text(
            box_pad,
            y + box_pad + j * line_pt + line_pt / 2,
            s,
            TABLE_SIZE,
            "bold" if bold else "normal",
            va="center",
        )
    y += box_h
    return items, y


def draw_table(ax, items, width, height):
    """Draw laid-out table items on ``ax``, whose size in points is (width, height)."""
    ax.set_xlim(0, width)
    ax.set_ylim(0, height)
    ax.axis("off")
    for item in items:
        if item[0] == "text":
            _, x, y, s, kwargs = item
            ax.text(x, height - y, s, **kwargs)
        elif item[0] == "line":
            _, x0, x1, y, kwargs = item
            ax.plot([x0, x1], [height - y] * 2, solid_capstyle="butt", **kwargs)
        else:
            _, x, y, w, h, _ = item
            ax.add_patch(
                Rectangle(
                    (x, height - y - h),
                    w,
                    h,
                    facecolor=LEGEND_BG,
                    edgecolor=LEGEND_EDGE,
                    linewidth=0.6,
                    zorder=0,
                )
            )


def check_text_fits(fig, ax, name):
    """Raise if any text of the axes extends beyond it (a table wider than its column)."""
    renderer = fig.canvas.get_renderer()
    limits = ax.get_window_extent(renderer)
    for t in ax.texts:
        box = t.get_window_extent(renderer)
        if box.x0 < limits.x0 - 1 or box.x1 > limits.x1 + 1:
            raise ValueError(
                f"Text {t.get_text()!r} in {name} is wider than the table "
                f"({box.x1 - box.x0:.0f} px of {limits.x1 - limits.x0:.0f} px); "
                "increase figure.tables_width_in"
            )


# ---------------------------------------------------------------------------
# Distributions of mutation effects (panel d)
# ---------------------------------------------------------------------------
def effect_bin_edges(pos_values, neg_values):
    """Bin edges shared by both classes: they cover all values, one bin centered on zero."""
    all_values = np.concatenate([pos_values, neg_values])
    width = (all_values.max() - all_values.min()) / EFFECT_N_BINS
    if width <= 0:
        raise ValueError("All mutation effects are identical; cannot make a histogram")
    first = int(np.round(all_values.min() / width))
    last = int(np.round(all_values.max() / width))
    return (np.arange(first, last + 2) - 0.5) * width


def effect_headings(effect, titles):
    """Title (the phenotype) and the P-value text (two lines) above a column of facets."""
    return titles[effect["phenotype"]], f"Mann–Whitney\n{format_p(effect['mw_p'])}"


def plot_effect_distributions(
    axes, axes_w_in, axes_h_in, effects, titles, pos_label, neg_label
):
    """Histograms of the mutation effects: one column per phenotype, one row per class.

    The positive branch class is the top row and the negative class the bottom row
    (``axes`` is 2 x number of phenotypes, sharing the x axis of each column and the y
    axis of all). The y axis is the fraction of the mutations of that class (so the
    classes with different numbers of mutations can be compared); each facet has a thick
    black line at the median and the number of mutations. The title of each column
    gives the phenotype and the Mann-Whitney P-value, and colored strips to the right
    of the last column name the classes.
    """
    classes = (
        (pos_label, POS_COLOR, "pos_values"),
        (neg_label, NEG_COLOR, "neg_values"),
    )
    binned = (
        []
    )  # per phenotype: bin centers, bar width, and (values, fractions) by class
    for effect in effects:
        values = [np.array(effect[key]) for _, _, key in classes]
        edges = effect_bin_edges(*values)
        fracs = [np.histogram(v, bins=edges)[0] / len(v) for v in values]
        binned.append(
            ((edges[:-1] + edges[1:]) / 2, edges[1] - edges[0], values, fracs)
        )
    y_max = max(f.max() for *_, fracs in binned for f in fracs)

    for j, (effect, (centers, width, values, fracs)) in enumerate(zip(effects, binned)):
        for i, (label, color, _) in enumerate(classes):
            ax = axes[i, j]
            ax.axvline(
                0, color="#999999", linewidth=0.6, linestyle=(0, (2, 2)), zorder=0
            )
            ax.bar(centers, fracs[i], width=0.9 * width, color=color, linewidth=0)
            median = float(np.median(values[i]))
            ax.plot(  # thick black line at the median, as tall as the highest bar
                [median, median],
                [0, fracs[i].max()],
                color="black",
                linewidth=MEDIAN_LINE_WIDTH,
                solid_capstyle="butt",
                zorder=4,
            )
            ax.text(
                0.98,
                0.93,
                f"n = {len(values[i])}",
                transform=ax.transAxes,
                ha="right",
                va="top",
                fontsize=EFFECT_TEXT_SIZE,
            )
            ax.tick_params(labelsize=EFFECT_TICK_SIZE, length=3, width=0.6)
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
            ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(nbins=5))
            ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(nbins=3))
            if j == len(effects) - 1:  # colored strip with the name of the class
                strip_frac = EFFECTS_STRIP_IN / axes_w_in
                x0 = 1 + EFFECTS_STRIP_GAP_IN / axes_w_in
                ax.add_patch(
                    Rectangle(
                        (x0, 0),
                        strip_frac,
                        1,
                        transform=ax.transAxes,
                        facecolor=color,
                        edgecolor="none",
                        clip_on=False,
                    )
                )
                name = capitalize(label)
                if (  # break a name that is longer than the strip after its hyphen
                    "-" in name
                    and text_width_in(ax.figure, name, EFFECT_STRIP_SIZE, "bold")
                    > 0.95 * axes_h_in
                ):
                    name = name.replace("-", "-\n", 1)
                ax.text(
                    x0 + strip_frac / 2,
                    0.5,
                    name,
                    transform=ax.transAxes,
                    rotation=270,
                    ha="center",
                    va="center",
                    color="white",
                    fontsize=EFFECT_STRIP_SIZE,
                    fontweight="bold",
                )
        title, p_text = effect_headings(effect, titles)
        axes[0, j].annotate(  # title with the phenotype, the P-value just under it
            title,
            xy=(0.5, 1),
            xycoords="axes fraction",
            xytext=(0, 23),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=EFFECT_TITLE_SIZE,
            fontweight="bold",
        )
        axes[0, j].annotate(
            p_text,
            xy=(0.5, 1),
            xycoords="axes fraction",
            xytext=(0, 3),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=EFFECT_TEXT_SIZE,
        )
        axes[0, j].set_xlim(centers[0] - width, centers[-1] + width)
    axes[0, 0].set_ylim(0, EFFECT_Y_HEADROOM * y_max)


def check_effect_text_fits(fig, axes, panel_left_in):
    """Raise if the headings of adjacent columns collide or leave panel d, or a strip
    label is too long for its strip."""
    renderer = fig.canvas.get_renderer()
    heading_boxes = []  # per column: boxes of the title and P-value above the facets
    for ax in axes[0]:
        top = ax.get_window_extent(renderer).y1
        boxes = [t.get_window_extent(renderer) for t in ax.texts]
        heading_boxes.append([b for b in boxes if b.y0 >= top - 1])
    min_gap = EFFECTS_HEADING_GAP_IN * fig.dpi
    for left, right in zip(heading_boxes[:-1], heading_boxes[1:]):
        if max(b.x1 for b in left) + min_gap > min(b.x0 for b in right):
            raise ValueError("Headings of adjacent columns in panel d are too close")
    panel_right = (
        axes[0, -1].get_window_extent(renderer).x1
        + (EFFECTS_STRIP_GAP_IN + EFFECTS_STRIP_IN) * fig.dpi
    )
    if min(b.x0 for b in heading_boxes[0]) < panel_left_in * fig.dpi or (
        max(b.x1 for b in heading_boxes[-1]) > panel_right
    ):
        raise ValueError("Headings of panel d extend beyond the panel")
    for ax in axes[:, -1]:
        limit = ax.get_window_extent(renderer)
        for t in ax.texts:
            if t.get_rotation() == 270:
                box = t.get_window_extent(renderer)
                if box.y1 - box.y0 > limit.y1 - limit.y0:
                    raise ValueError(
                        f"Class name {t.get_text()!r} in panel d is longer than its strip"
                    )


# ---------------------------------------------------------------------------
# IC50s of the neutralization curves (panel e)
# ---------------------------------------------------------------------------
# direction of the arrow for each kind of IC50: "lower" means the true IC50 is above the
# value (which is the highest concentration tested), "upper" that it is below the lowest
IC50_ARROW_DIRECTION = {"interpolated": 0, "lower": 1, "upper": -1}


def read_ic50_data(ic50s_path, strains_path, sets, assays, ref_label):
    """Read the IC50 of each strain of panel e in each assay.

    Returns ``(rows, groups, units, camels)``: ``rows`` has a dict for each strain in the
    order of plotting (``label``, ``strain`` (name) and ``mutations``, ``color``, ``marker``, ``kind`` (reference, camel or human), and
    ``ic50``, a dict from assay to the tuple of the IC50 of the fit to the mean over
    replicates and its bound), ``groups`` a dict for each group of strains named at the right
    (``text``, ``color``, ``rows`` with the indices into ``rows``), ``units`` the
    concentration units of each assay, and ``camels`` the names of the camel strains of the
    sets (all with the same spike protein, so shown as one row).
    """
    fits = pd.read_csv(ic50s_path, keep_default_na=False)
    needed = [
        "assay",
        "mutations",
        "strain",
        "strain_alias",
        "concentration_units",
        "replicate",
        "ic50",
        "ic50_bound",
    ]
    if missing := [c for c in needed if c not in fits.columns]:
        raise ValueError(f"{ic50s_path} lacks columns {missing}")
    if bad := set(fits["ic50_bound"]) - set(IC50_ARROW_DIRECTION):
        raise ValueError(f"unexpected ic50_bound {sorted(bad)} in {ic50s_path}")
    fits = fits[fits["replicate"].astype(str) == "average"]  # the fits to the mean
    assay_names = [a["assay"] for a in assays]
    if set(fits["assay"]) != set(assay_names):
        raise ValueError(
            f"assays in {ic50s_path} {sorted(set(fits['assay']))} differ from the "
            f"assays in neutcurve.assays {sorted(assay_names)}"
        )
    units = {}
    for assay in assay_names:
        unit = set(fits.loc[fits["assay"] == assay, "concentration_units"])
        if len(unit) != 1:
            raise ValueError(f"{assay!r} needs exactly one concentration unit: {unit}")
        units[assay] = unit.pop()

    def ic50_of(select, name):
        """IC50 and its bound in each assay, and the mutations, of the strain `select(fits)`."""
        found, mutations = {}, set()
        for assay in assay_names:
            sub = fits[(fits["assay"] == assay) & select(fits)]
            if len(sub) != 1:
                raise ValueError(
                    f"expected one fit to the mean for {name!r} in {assay!r} in "
                    f"{ic50s_path}, found {len(sub)}"
                )
            found[assay] = (float(sub["ic50"].item()), sub["ic50_bound"].item())
            mutations.add(sub["mutations"].item())
        if len(mutations) != 1:
            raise ValueError(f"{name!r} has different mutations in different assays")
        return found, mutations.pop()

    def by_name(name):
        return lambda f: (f["strain"] == name) | (f["strain_alias"] == name)

    strains = pd.read_csv(strains_path, sep="\t", dtype=str, keep_default_na=False)
    if missing := [
        c for c in ["strain", "experimental_group", "host"] if c not in strains.columns
    ]:
        raise ValueError(f"{strains_path} lacks columns {missing}")
    if bad := set(strains["host"]) - set(HOSTS):
        raise ValueError(
            f"hosts in {strains_path} must be in {HOSTS}, not {sorted(bad)}"
        )
    if len(sets) > len(IC50_MARKERS["human"]):
        raise ValueError(
            f"{len(sets)} sets but only {len(IC50_MARKERS['human'])} human markers for panel e"
        )

    camels = []  # (name, IC50s, mutations) of the camel strain of each set
    humans = []  # (name of the group, rows) of the human strains of each set
    for set_cfg, marker in zip(sets, IC50_MARKERS["human"]):
        group = set_cfg["experimental_group"]
        in_set = strains[strains["experimental_group"] == group]
        camel_names = in_set.loc[in_set["host"] == "camel", "strain"].tolist()
        if len(camel_names) != 1:
            raise ValueError(
                f"{group!r} needs exactly one camel strain, has {camel_names}"
            )
        camels.append(
            (camel_names[0], *ic50_of(by_name(camel_names[0]), camel_names[0]))
        )
        human_rows = []
        for name in in_set.loc[in_set["host"] == "human", "strain"]:
            ic50, mutations = ic50_of(by_name(name), name)
            human_rows.append(
                {
                    "label": f"{name} ({mutations})" if mutations else name,
                    "strain": name,
                    "mutations": mutations,
                    "color": TIP_COLORS["human"],
                    "marker": marker,
                    "ic50": ic50,
                }
            )
        if not human_rows:
            raise ValueError(f"{group!r} has no human strain")
        humans.append((f"{set_cfg['title']} human strains", human_rows))

    # the camel strains of the sets have the same spike, so they are shown once
    if len({mutations for _, _, mutations in camels}) != 1 or any(
        ic50 != camels[0][1] for _, ic50, _ in camels
    ):
        raise ValueError(
            "the camel strains of the sets have different spikes or IC50s, so they cannot "
            f"be shown as one row: {[(n, m) for n, _, m in camels]}"
        )
    ref_ic50, _ = ic50_of(lambda f: f["mutations"] == "", ref_label)
    rows = [
        {
            "label": ref_label,
            "strain": ref_label,
            "mutations": "",
            "color": IC50_REFERENCE_COLOR,
            "marker": IC50_MARKERS["reference"],
            "ic50": ref_ic50,
            "kind": "reference",
        },
        {
            "label": (
                f"{IC50_CAMEL_LABEL} ({camels[0][2]})"
                if camels[0][2]
                else IC50_CAMEL_LABEL
            ),
            "strain": camels[0][0],
            "mutations": camels[0][2],
            "color": TIP_COLORS["camel"],
            "marker": IC50_MARKERS["camel"],
            "ic50": camels[0][1],
            "kind": "camel",
        },
    ]
    groups = []
    for text, human_rows in humans:
        first = len(rows)
        rows += [{**r, "kind": "human"} for r in human_rows]
        groups.append(
            {
                "text": text,
                "color": TIP_COLORS["human"],
                "rows": list(range(first, len(rows))),
            }
        )
    return rows, groups, units, list(dict.fromkeys(name for name, _, _ in camels))


def log_axis_ticks(fig, lo, hi, width_in):
    """Labeled tick values between ``lo`` and ``hi`` on a log axis ``width_in`` inches wide.

    Round numbers (the mantissas of ``IC50_TICK_TIERS`` times a power of 10) are added one
    tier at a time, most round first, skipping any whose label would come within
    ``IC50_TICK_GAP_IN`` of the label of a tick already chosen, until there are at least
    ``IC50_TICKS_MIN`` ticks.
    """
    log_span = math.log10(hi) - math.log10(lo)
    widths = {}  # width in inches of the label of each tick value

    def label_w(v):
        if v not in widths:
            widths[v] = text_width_in(fig, f"{v:g}", EFFECT_TICK_SIZE)
        return widths[v]

    margin = IC50_GAP_IN / 2 - 0.02  # how far a label may stick out of the facet

    def inside(v):
        position = (math.log10(v) - math.log10(lo)) / log_span * width_in
        return (
            position - label_w(v) / 2 >= -margin
            and position + label_w(v) / 2 <= width_in + margin
        )

    ticks = []
    for tier in IC50_TICK_TIERS:
        for mantissa in tier:
            for power in range(
                math.floor(math.log10(lo)) - 1, math.ceil(math.log10(hi)) + 1
            ):
                v = round(mantissa * 10.0**power, 12)
                if (
                    lo <= v <= hi
                    and inside(v)
                    and all(
                        abs(math.log10(v) - math.log10(t)) / log_span * width_in
                        >= (label_w(v) + label_w(t)) / 2 + IC50_TICK_GAP_IN
                        for t in ticks
                    )
                ):
                    ticks.append(v)
        if len(ticks) >= IC50_TICKS_MIN:
            break
    if not ticks:
        raise ValueError(f"no ticks between {lo:g} and {hi:g}")
    return sorted(ticks)


def wrap_to_width(fig, text, size, width_in, weight="normal"):
    """Break text at spaces into lines that are at most ``width_in`` inches wide."""
    lines, line = [], ""
    for word in text.split():
        trial = f"{line} {word}".strip()
        if line and text_width_in(fig, trial, size, weight) > width_in:
            lines.append(line)
            line = word
        else:
            line = trial
    lines.append(line)
    if any(text_width_in(fig, ln, size, weight) > width_in for ln in lines):
        raise ValueError(f"{text!r} cannot be wrapped to {width_in:.2f} inches")
    return "\n".join(lines)


def plot_ic50_panel(fig, rows, groups, assays, units, inverse_assays):
    """Draw panel e (see the module docstring); return, in inches, the bottom of the key, the
    horizontal center of the plot (strain names and facets), the top of the facet titles, the
    right edge of the panel (facets and margin) and the right edge of the key.
    """
    n_cols = len(assays)
    label_w = max(text_width_in(fig, r["label"], IC50_LABEL_SIZE) for r in rows)
    left_in = IC50_LEFT_PAD_IN + label_w + IC50_LABEL_PAD_IN
    facets_w = n_cols * IC50_FACET_WIDTH_IN + (n_cols - 1) * IC50_GAP_IN
    right_in = left_in + facets_w + IC50_RIGHT_MARGIN_IN
    if right_in > FIG_WIDTH_IN:
        raise ValueError(
            f"Panel e is {right_in:.2f} in wide, wider than the figure ({FIG_WIDTH_IN} in)"
        )

    ys = list(range(len(rows)))  # one evenly spaced row per strain
    n_units = ys[-1] + 2 * IC50_YPAD_ROWS
    axes_h_in = IC50_HEIGHT_IN - IC50_TOP_PAD_IN - IC50_BOTTOM_IN
    pitch_pt = axes_h_in / n_units * 72
    if pitch_pt < 1.2 * IC50_LABEL_SIZE:
        raise ValueError(
            f"Panel e is too short for {len(rows)} rows ({pitch_pt:.1f} points per row)"
        )
    print(
        f"  Panel e: {len(rows)} rows in {n_cols} facets of {IC50_FACET_WIDTH_IN:.2f} x "
        f"{axes_h_in:.2f} in, {pitch_pt:.1f} points per row, {right_in:.2f} in wide"
    )

    gs = fig.add_gridspec(
        nrows=1,
        ncols=n_cols,
        left=left_in / FIG_WIDTH_IN,
        right=(left_in + facets_w) / FIG_WIDTH_IN,
        bottom=IC50_BOTTOM_IN / FIG_HEIGHT_IN,
        top=(IC50_HEIGHT_IN - IC50_TOP_PAD_IN) / FIG_HEIGHT_IN,
        wspace=IC50_GAP_IN / IC50_FACET_WIDTH_IN,
    )
    axes = gs.subplots(sharey="all", squeeze=False)[0]
    axes[0].set_yticks(ys)
    axes[0].set_yticklabels([r["label"] for r in rows])
    arrow_frac = (IC50_ARROW_PT + IC50_ARROW_MARGIN_PT) / (IC50_FACET_WIDTH_IN * 72)
    for ax, assay in zip(axes, assays):
        name = assay["assay"]
        # for the inverse assays 1 / IC50 is plotted, so the true value of an IC50 beyond
        # the limit of the concentrations tested is on the opposite side
        inverse = name in inverse_assays
        values = [
            1 / r["ic50"][name][0] if inverse else r["ic50"][name][0] for r in rows
        ]
        directions = [
            IC50_ARROW_DIRECTION[r["ic50"][name][1]] * (-1 if inverse else 1)
            for r in rows
        ]
        camel_value = next(v for r, v in zip(rows, values) if r["kind"] == "camel")
        # x limits: a fraction of the range of the values (in log10 units) beyond the lowest and
        # highest, or more on the side of the arrows so that they fit in the facet
        logs = [math.log10(v) for v in values]
        span = max(logs) - min(logs)
        if span <= 0:
            raise ValueError(f"all IC50s of {name!r} are the same")
        pad = IC50_XPAD_FRAC * span
        pad_lo = pad_hi = pad
        if 1 in directions and -1 in directions:
            pad_lo = pad_hi = max(pad, arrow_frac * span / (1 - 2 * arrow_frac))
        elif 1 in directions:
            pad_hi = max(pad, arrow_frac * (span + pad) / (1 - arrow_frac))
        elif -1 in directions:
            pad_lo = max(pad, arrow_frac * (span + pad) / (1 - arrow_frac))
        lo, hi = 10 ** (min(logs) - pad_lo), 10 ** (max(logs) + pad_hi)
        ax.set_xscale("log")
        ax.set_xlim(lo, hi)
        ax.set_ylim(ys[-1] + IC50_YPAD_ROWS, ys[0] - IC50_YPAD_ROWS)  # first row on top
        ax.xaxis.set_major_locator(
            matplotlib.ticker.FixedLocator(
                log_axis_ticks(fig, lo, hi, IC50_FACET_WIDTH_IN)
            )
        )
        ax.xaxis.set_major_formatter(
            matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}")
        )
        ax.xaxis.set_minor_locator(
            matplotlib.ticker.LogLocator(base=10, subs=np.arange(2, 10), numticks=100)
        )  # unlabeled minor ticks show that the axis is logarithmic
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax.tick_params(axis="x", which="major", labelsize=EFFECT_TICK_SIZE, length=3)
        ax.tick_params(axis="x", which="minor", length=1.5)
        ax.tick_params(axis="y", labelsize=IC50_LABEL_SIZE, length=2.5)
        ax.set_xlabel(
            (
                f"1 / IC50 ({units[name]})$^{{-1}}$"
                if inverse
                else f"IC50 ({units[name]})"
            ),
            fontsize=EFFECT_LABEL_SIZE,
        )
        ax.set_title(
            wrap_to_width(
                fig, assay["title"], EFFECT_TITLE_SIZE, IC50_FACET_WIDTH_IN, "bold"
            ),
            fontsize=EFFECT_TITLE_SIZE,
            fontweight="bold",
            pad=4,
        )
        ax.axvline(  # the value of the camel strain at the root of the outbreaks
            camel_value,
            color=IC50_CAMEL_LINE_COLOR,
            linestyle=":",
            linewidth=IC50_CAMEL_LINE_WIDTH,
            zorder=1,
        )
        for row, y, value, direction in zip(rows, ys, values, directions):
            ax.plot(
                [value],
                [y],
                marker=row["marker"],
                color=row["color"],
                markersize=IC50_MARKER_SIZE,
                markeredgewidth=0,
                linestyle="none",
                zorder=3,
            )
            if (
                direction
            ):  # at the limit of the tested concentrations: arrow to the true value
                x_px, y_px = ax.transData.transform((value, y))
                tip, _ = ax.transData.inverted().transform(
                    (x_px + direction * IC50_ARROW_PT * fig.dpi / 72, y_px)
                )
                ax.annotate(
                    "",
                    xy=(tip, y),
                    xytext=(value, y),
                    arrowprops={
                        "arrowstyle": "-|>",
                        "color": row["color"],
                        "linewidth": 0.9,
                        "shrinkA": IC50_MARKER_SIZE / 2,
                        "shrinkB": 0,
                        "mutation_scale": 6,
                    },
                    zorder=2,
                )
                print(
                    f"    {name}, {row['label']}: IC50 at the limit of the tested "
                    f"concentrations (plotted at {value:g}), arrow "
                    f"{'right' if direction > 0 else 'left'}"
                )
    # key to the shapes just below the lowest part of the facets (their x labels)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    axes_bottom_in = min(ax.get_tightbbox(renderer).y0 for ax in axes) / fig.dpi
    titles_top_in = (
        max(ax.title.get_window_extent(renderer).y1 for ax in axes) / fig.dpi
    )
    entries = [
        (next(r for r in rows if r["kind"] == "reference"), IC50_REFERENCE_KEY_LABEL),
        (next(r for r in rows if r["kind"] == "camel"), IC50_CAMEL_LABEL),
    ] + [(rows[g["rows"][0]], g["text"]) for g in groups]
    key = fig.legend(
        handles=[
            Line2D(
                [],
                [],
                marker=row["marker"],
                color=row["color"],
                linestyle="none",
                markersize=IC50_MARKER_SIZE,
                markeredgewidth=0,
                label=text,
            )
            for row, text in entries
        ],
        loc="upper left",
        bbox_to_anchor=(
            IC50_LEFT_PAD_IN / FIG_WIDTH_IN,
            (axes_bottom_in - IC50_KEY_GAP_IN) / FIG_HEIGHT_IN,
        ),
        bbox_transform=fig.transFigure,
        ncol=len(entries),
        frameon=False,
        fontsize=IC50_LABEL_SIZE,
        numpoints=1,
        handletextpad=0.3,
        columnspacing=1.6,
        borderaxespad=0,
        borderpad=0,
    )
    fig.canvas.draw()
    box = key.get_window_extent(renderer)
    if box.x1 / fig.dpi > FIG_WIDTH_IN - IC50_RIGHT_MARGIN_IN:
        raise ValueError("The key below panel e is wider than the figure")
    return (
        box.y0 / fig.dpi,
        (IC50_LEFT_PAD_IN + left_in + facets_w) / 2,
        titles_top_in,
        right_in,
        box.x1 / fig.dpi,
    )


def read_binding_data(fits_path, points_path, rows, cfg):
    """Read the fits and points of the binding curves of panel f.

    ``rows`` are the strains of panel e (from ``read_ic50_data``): each strain of the binding
    data must be one of them (same name and mutations), and has its marker; it also has its
    color, except that the human strains are given the shades of ``cfg["human_colors"]``. Returns
    ``(curves, unit)``: ``curves`` has a dict for each strain in the order of ``rows``
    (``strain``, ``color``, ``marker``, the measured ``concentrations`` and ``fractions``, and
    ``params``, the midpoint, slope, bottom and top of the fitted Hill curve) and ``unit`` is
    the concentration unit.
    """
    fits = pd.read_csv(fits_path, keep_default_na=False)
    points = pd.read_csv(points_path, keep_default_na=False)
    for path, table, needed in [
        (
            fits_path,
            fits,
            ["strain", "mutations", "concentration_units", "replicate"]
            + ["midpoint", "slope", "bottom", "top"],
        ),
        (
            points_path,
            points,
            ["strain", "mutations", "concentration", "fraction_binding"],
        ),
    ]:
        if missing := [c for c in needed if c not in table.columns]:
            raise ValueError(f"{path} lacks columns {missing}")
    if set(fits["replicate"].astype(str)) != {"average"}:
        raise ValueError(f"{fits_path} must have only the fits to the mean")
    if not fits["strain"].is_unique or set(points["strain"]) != set(fits["strain"]):
        raise ValueError(f"the strains of {fits_path} and {points_path} differ")
    if (points["concentration"] <= 0).any():
        raise ValueError(f"{points_path} has concentrations that are not above zero")
    units = set(fits["concentration_units"])
    if units != {cfg["concentration_units"]}:
        raise ValueError(
            f"{fits_path} has units {sorted(units)}, not binding.concentration_units "
            f"{cfg['concentration_units']!r}"
        )
    curves = []
    for row in rows:
        fit = fits[fits["strain"] == row["strain"]]
        if fit.empty:
            continue
        fit = fit.iloc[0]
        if fit["mutations"] != row["mutations"]:
            raise ValueError(
                f"{row['strain']!r} has mutations {fit['mutations']!r} in {fits_path} "
                f"but {row['mutations']!r} in panel e"
            )
        sub = points[points["strain"] == row["strain"]]
        curves.append(
            {
                "strain": row["strain"],
                "label": (  # strain name and, on the next line, its mutations
                    f"{row['strain']}\n({row['mutations']})"
                    if row["mutations"]
                    else row["strain"]
                ),
                "kind": row["kind"],
                "color": row["color"],
                "marker": row["marker"],
                "concentrations": sub["concentration"].to_numpy(),
                "fractions": sub["fraction_binding"].to_numpy(),
                "params": {
                    k: float(fit[k]) for k in ["midpoint", "slope", "bottom", "top"]
                },
            }
        )
    if unknown := set(fits["strain"]) - {c["strain"] for c in curves}:
        raise ValueError(
            f"the strains {sorted(unknown)} of {fits_path} are not strains of panel e"
        )
    # the human strains are different shades (listed in the order of panel e)
    humans = [c for c in curves if c["kind"] == "human"]
    if len(humans) != len(cfg["human_colors"]):
        raise ValueError(
            f"{len(humans)} human strains in the binding data but "
            f"{len(cfg['human_colors'])} binding.human_colors"
        )
    for curve, color in zip(humans, cfg["human_colors"]):
        curve["color"] = color
        print(f"  Panel f: {curve['strain']} in {curve['color']}")
    return curves, units.pop()


def plot_binding_panel(fig, curves, left_in, titles_top_in, letter_top_in, cfg):
    """Draw panel f (see the module docstring).

    The letter f is ``left_in`` from the left of the figure with its top ``letter_top_in`` above
    the bottom of the figure. The plot (axes) starts ``BIND_TITLE_DROP_IN`` below
    ``titles_top_in``, the top of the facet titles of panel e, with the title centered over the
    plot (tick labels and axes) just above it. The legend is below the plot and ends
    ``BIND_BOTTOM_MARGIN_IN`` above the bottom of the figure, so the bottom of the plot is
    wherever leaves room for the legend.
    """
    axes_left_in = left_in + BIND_LEFT_IN
    axes_right_in = FIG_WIDTH_IN - IC50_RIGHT_MARGIN_IN
    axes_w_in = axes_right_in - axes_left_in
    if axes_w_in < BIND_MIN_AXES_IN:
        raise ValueError(
            f"Panel f has axes {axes_w_in:.2f} in wide, narrower than {BIND_MIN_AXES_IN} in"
        )
    axes_top_in = titles_top_in - BIND_TITLE_DROP_IN

    def set_axes_bottom(ax, bottom_in):
        ax.set_position(
            [
                axes_left_in / FIG_WIDTH_IN,
                bottom_in / FIG_HEIGHT_IN,
                axes_w_in / FIG_WIDTH_IN,
                (axes_top_in - bottom_in) / FIG_HEIGHT_IN,
            ]
        )

    ax = fig.add_axes([0, 0, 1, 1])
    set_axes_bottom(ax, IC50_BOTTOM_IN)  # provisional, moved up below for the legend
    all_concs = np.concatenate([c["concentrations"] for c in curves])
    lo, hi = all_concs.min(), all_concs.max()
    pad = IC50_XPAD_FRAC * math.log10(hi / lo)  # in log10 units
    xlim = (lo / 10**pad, hi * 10**pad)
    ax.set_xscale("log")
    ax.set_xlim(*xlim)
    ax.set_ylim(-BIND_YPAD, 1 + BIND_YPAD)
    ax.xaxis.set_major_locator(
        matplotlib.ticker.FixedLocator(log_axis_ticks(fig, *xlim, axes_w_in))
    )
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_locator(
        matplotlib.ticker.LogLocator(base=10, subs=np.arange(2, 10), numticks=100)
    )  # unlabeled minor ticks show that the axis is logarithmic
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.yaxis.set_major_locator(matplotlib.ticker.MultipleLocator(0.2))
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.tick_params(axis="both", which="major", labelsize=EFFECT_TICK_SIZE, length=3)
    ax.tick_params(axis="x", which="minor", length=1.5)
    ax.set_xlabel(cfg["xlabel"], fontsize=EFFECT_LABEL_SIZE)
    ax.set_ylabel(cfg["ylabel"], fontsize=EFFECT_LABEL_SIZE)
    grid = np.logspace(math.log10(lo), math.log10(hi), BIND_N_CURVE)
    for curve in curves:
        p = curve["params"]
        ax.plot(  # the fitted curve
            grid,
            HillCurve.evaluate(
                grid,
                p["midpoint"],
                p["slope"],
                p["bottom"],
                p["top"],
                cfg["infectivity_or_neutralized"],
            ),
            color=curve["color"],
            linewidth=BIND_LINE_WIDTH,
            zorder=2,
        )
        ax.plot(  # the measurements
            curve["concentrations"],
            curve["fractions"],
            marker=curve["marker"],
            color=curve["color"],
            markersize=BIND_MARKER_SIZE,
            markeredgewidth=0,
            linestyle="none",
            zorder=3,
        )
    # legend just below the lowest part of the plot (its x label); the legend is measured at
    # the provisional position, then the plot and legend are moved up to make room for it
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    plot_box = ax.get_tightbbox(renderer)  # tick labels and axis labels included
    below_in = IC50_BOTTOM_IN - plot_box.y0 / fig.dpi  # tick labels and x label
    legend = fig.legend(
        handles=[
            Line2D(
                [],
                [],
                color=c["color"],
                marker=c["marker"],
                linewidth=BIND_LINE_WIDTH,
                markersize=BIND_MARKER_SIZE,
                markeredgewidth=0,
                label=c["label"],
            )
            for c in curves
        ],
        loc="upper left",
        bbox_to_anchor=(0, 0),
        bbox_transform=fig.transFigure,
        ncol=1,
        frameon=False,
        fontsize=IC50_LABEL_SIZE,
        numpoints=1,
        handletextpad=0.3,
        labelspacing=BIND_LEGEND_SPACING,
        borderaxespad=0,
        borderpad=0,
    )
    fig.canvas.draw()
    legend_h_in = legend.get_window_extent(renderer).height / fig.dpi
    axes_bottom_in = BIND_BOTTOM_MARGIN_IN + legend_h_in + IC50_KEY_GAP_IN + below_in
    if axes_top_in - axes_bottom_in < BIND_MIN_AXES_HEIGHT_IN:
        raise ValueError(
            f"Panel f has axes {axes_top_in - axes_bottom_in:.2f} in tall, shorter than "
            f"{BIND_MIN_AXES_HEIGHT_IN} in (the legend is {legend_h_in:.2f} in tall)"
        )
    set_axes_bottom(ax, axes_bottom_in)
    legend.set_bbox_to_anchor(
        (
            axes_left_in / FIG_WIDTH_IN,
            (axes_bottom_in - below_in - IC50_KEY_GAP_IN) / FIG_HEIGHT_IN,
        ),
        transform=fig.transFigure,
    )
    title = fig.text(  # centered over the plot, just above it
        (plot_box.x0 + plot_box.x1) / 2 / fig.dpi / FIG_WIDTH_IN,
        (axes_top_in + IC50_TITLE_GAP_IN) / FIG_HEIGHT_IN,
        cfg["title"],
        fontsize=TABLE_TITLE_SIZE,
        fontweight="bold",
        ha="center",
        va="bottom",
    )
    fig.canvas.draw()
    legend_box = legend.get_window_extent(renderer)
    title_box = title.get_window_extent(renderer)
    if legend_box.y0 / fig.dpi < BIND_BOTTOM_MARGIN_IN - 0.005:
        raise ValueError(
            f"The legend of panel f is {legend_box.y0 / fig.dpi:.3f} in above the bottom of "
            f"the figure, less than the margin of {BIND_BOTTOM_MARGIN_IN} in"
        )
    if legend_box.x1 / fig.dpi > axes_right_in:
        raise ValueError("The legend of panel f is wider than the panel")
    letter_w_in = text_width_in(fig, "f", LETTER_SIZE, "bold")
    if title_box.x0 / fig.dpi < left_in + letter_w_in + BIND_LETTER_GAP_IN:
        raise ValueError("The title of panel f is too close to the letter f")
    if title_box.x1 / fig.dpi > FIG_WIDTH_IN - IC50_RIGHT_MARGIN_IN:
        raise ValueError("The title of panel f is wider than the figure")
    fig.text(  # the letter is level with the letter of panel e
        left_in / FIG_WIDTH_IN,
        letter_top_in / FIG_HEIGHT_IN,
        "f",
        fontsize=LETTER_SIZE,
        fontweight="bold",
        ha="left",
        va="top",
    )
    print(
        f"  Panel f: axes {axes_w_in:.2f} x {axes_top_in - axes_bottom_in:.2f} in "
        f"(bottom {axes_bottom_in:.2f} in above the figure bottom; panel e facets "
        f"{IC50_BOTTOM_IN:.2f}), x limits {xlim[0]:.3g}-{xlim[1]:.3g}, legend "
        f"{legend_h_in:.2f} in tall and {legend_box.y0 / fig.dpi:.3f} in above the figure "
        f"bottom, title {title_box.x0 / fig.dpi:.2f}-{title_box.x1 / fig.dpi:.2f} in, "
        f"{(letter_top_in - title_box.y1 / fig.dpi):.3f} in below the top of the letter"
    )


# ---------------------------------------------------------------------------
# Load tree and validate
# ---------------------------------------------------------------------------
print(f"Loading {json_path} for branch type {branch_type!r}...")
tree, _ = bt.load_JSON(json_path, treeType="divergence", stats=False)
leaves = tree.get_external()
leaf_by_name = {k.name: k for k in leaves}
print(f"  {len(leaves)} tips, {len(tree.Objects)} branches")

hosts = get_tip_hosts(tree)
print(f"  Tip hosts: { {h: sum(v == h for v in hosts.values()) for h in HOSTS} }")

is_pos = classify_branches(tree, hosts)
print(
    f"  Branches in positive class ({branch_cfg['positive']['value']!r}): "
    f"{sum(is_pos.values())} of {len(is_pos)}"
)

ref_accession = fig_cfg["reference_strain"]["accession"]
if ref_accession not in leaf_by_name:
    raise ValueError(f"Reference strain {ref_accession!r} is not a tip in the tree")

labels = read_strain_labels(
    label_strains_path,
    set(leaf_by_name),
    ref_accession,
    fig_cfg["reference_strain"]["label"],
)
print(f"  Labeling {len(labels)} strains")

# collapse identical sequences into single tips (the full tree is kept for the outbreak
# definitions and branch classes; plotting uses the collapsed tree)
plot_tree, info = collapse_identical_tips(tree, hosts, labels, ref_accession)
n_mixed = sum(1 for v in info.values() if v["human"] and v["camel"])
print(
    f"  Collapsed identical sequences: {len(leaves)} tips -> {len(info)} plotted tips "
    f"(largest has {max(v['n'] for v in info.values())} sequences; {n_mixed} contain "
    "both hosts)"
)
plot_nodes = {k.name: k for k in plot_tree.Objects}

zooms = []
for outbreak in fig_cfg["outbreaks"]:
    value = outbreak["annotation_value"]
    names = [k.name for k in leaves if k.traits.get("outbreak") == value]
    if not names:
        raise ValueError(f"No tips annotated with outbreak {value!r}")
    # the outbreak is the smallest clade containing all of its annotated sequences
    clade_root = plot_nodes[tree.find_MRCA(*names).name]
    n_seq = len(tree.find_MRCA(*names).leaves)
    clade_leaves = [k for k in descendants(clade_root) if k.is_leaf()]
    clade_ys = [k.y for k in clade_leaves]
    print(
        f"  Outbreak {value!r}: {len(names)} annotated sequences; MRCA clade has "
        f"{n_seq} sequences in {len(clade_leaves)} plotted tips"
    )
    # the closest non-human strain is shown in the zoom too, in an extra row
    extra_tip, extra_path = closest_nonhuman_tip(plot_tree, info, clade_root, value)
    zoom_leaves = clade_leaves + [extra_tip]
    zooms.append(
        {
            "value": value,
            "label": outbreak["label"],
            "bar_gap_pt": outbreak["scale_bar_gap_pt"],
            "clade_root": clade_root,
            "extra_tip": extra_tip,
            "extra_path": extra_path,
            "n_seq": n_seq,
            "n_rows": len(zoom_leaves) + ZOOM_EXTRA_GAP_ROWS,
            "max_n": max(info[k.name]["n"] for k in zoom_leaves),
            "tip_names": {k.name for k in zoom_leaves},
            "mean_y": sum(clade_ys) / len(clade_ys),
        }
    )
# order zoomed panels top to bottom by position of the clade in the main tree
# (baltic y increases upward) so that the links do not cross
zooms.sort(key=lambda z: -z["mean_y"])

# strains in a zoomed clade are labeled in its panel, the others in the full tree
zoomed_tips = set().union(*(z["tip_names"] for z in zooms))
main_label_names = [n for n, v in info.items() if v["label"] and n not in zoomed_tips]
print(
    f"  Labeled in zoomed panels: "
    f"{sum(1 for n in zoomed_tips if info[n]['label'])}; in the full tree: "
    f"{len(main_label_names)}"
)

# summary statistics for the tables of panels b and c
spike_stats = load_stats(spike_stats_path, ["S"], need_effects=True)
genome_stats = load_stats(genome_stats_path, ["S", "other"])
if genome_stats["spike_only"]:
    raise ValueError(f"{genome_stats_path} is for a spike-only tree, not a genome tree")
pos_label, neg_label = spike_stats["pos"], spike_stats["neg"]
if (genome_stats["pos"], genome_stats["neg"]) != (pos_label, neg_label):
    raise ValueError("Spike and genome statistics have different branch class labels")
col_heads = [
    (capitalize(pos_label), POS_COLOR),
    (capitalize(neg_label), NEG_COLOR),
]
spike_group = spike_stats["groups"]["S"]
inter = genome_stats["interaction"]
tables = [
    layout_table(
        TABLE_WIDTH_PT,
        "b",
        f"Spike: {pos_label} vs. {neg_label} branches",
        col_heads,
        [count_block(None, spike_group, pos_label, neg_label)],
        [
            ("Test that the two ratios differ", False),
            (format_p(spike_group["fisher_p"]) + " (Fisher's exact test)", True),
        ],
    ),
    layout_table(
        TABLE_WIDTH_PT,
        "c",
        "Spike vs. non-spike genes",
        col_heads,
        [
            count_block("Spike", genome_stats["groups"]["S"], pos_label, neg_label),
            count_block(
                "Non-spike genes", genome_stats["groups"]["other"], pos_label, neg_label
            ),
        ],
        [
            ("Spike odds ratio ÷ non-spike odds ratio", False),
            (
                f"= {inter['ror']:.2f} "
                f"(95% CI {inter['ror_low']:.2f}–{inter['ror_high']:.2f})",
                False,
            ),
            (format_p(inter["p_greater"]) + " (one-sided: spike > non-spike)", True),
        ],
    ),
]
if show_experiments:
    # IC50s of the neutralization curves for panel e
    ic50_rows, ic50_groups, ic50_units, ic50_camels = read_ic50_data(
        ic50s_path,
        label_strains_path,
        neutcurve_cfg["sets"],
        neutcurve_cfg["assays"],
        fig_cfg["reference_strain"]["label"],
    )
    bind_curves, bind_unit = read_binding_data(
        binding_fits_path, binding_points_path, ic50_rows, binding_cfg
    )
    ic50_inverse_assays = fig_cfg["ic50_inverse_assays"]
    if unknown := set(ic50_inverse_assays) - {
        a["assay"] for a in neutcurve_cfg["assays"]
    }:
        raise ValueError(
            f"figure.ic50_inverse_assays has assays not in neutcurve: {unknown}"
        )
    ic50_note = []
    if len(ic50_camels) > 1:  # the camel strains of the outbreaks share one row
        ic50_note.append(
            f"The camel roots of {', '.join(ic50_camels[:-1])} and {ic50_camels[-1]} are the "
            f"same for {'both' if len(ic50_camels) == 2 else 'all'} outbreaks."
        )
    print(f"  Panel e: {len(ic50_rows)} rows, camel strains {ic50_camels}")
    print(
        f"  Panel f: binding curves of {[c['strain'] for c in bind_curves]} "
        f"(concentration in {bind_unit})"
    )
else:
    print("  Panels e and f are not drawn for this branch class")
print(
    f"  Panel b: spike counts {spike_group}\n  Panel c: spike "
    f"{genome_stats['groups']['S']}, other {genome_stats['groups']['other']}, "
    f"interaction {inter}"
)

# ---------------------------------------------------------------------------
# Draw figure
# ---------------------------------------------------------------------------
fig = plt.figure(figsize=(FIG_WIDTH_IN, FIG_HEIGHT_IN))
# panel a (tree and right column with the legend and zoomed panels): the legend, then each
# zoomed panel preceded by a gap (rows of the grid are given in points, so the grid has no
# extra spacing between rows)
avail_pt = TOP_HEIGHT_IN * 72 * (GRID["top"] - GRID["bottom"])
zoom_rows = [z["n_rows"] + ZOOM_BOTTOM_ROWS for z in zooms]
gaps = [LEGEND_GAP_PT] + [ZOOM_GAP_PT] * (len(zooms) - 1)
row_pt = (avail_pt - LEGEND_PT - sum(gaps)) / sum(zoom_rows)  # points per tip row
if row_pt <= 0:
    raise ValueError("Figure is too short for the legend and zoomed panels")
print(f"  Zoomed panels: {row_pt:.1f} points between tip rows")
heights = [LEGEND_PT]
for gap, rows in zip(gaps, zoom_rows):
    heights += [gap, row_pt * rows]
gs = fig.add_gridspec(
    nrows=len(heights),
    ncols=2,
    width_ratios=[TREE_WIDTH_RATIO, 1],
    height_ratios=heights,
    wspace=0.12,
    hspace=0,
    left=GRID["left"] * PANEL_A_FRAC,
    right=GRID["right"] * PANEL_A_FRAC,
    bottom=top_frac(GRID["bottom"]),
    top=top_frac(GRID["top"]),
)
ax_main = fig.add_subplot(gs[:, 0])
plot_main_tree(fig, ax_main, plot_tree, is_pos, info, main_label_names)
for i, zoom in enumerate(zooms):
    ax_zoom = fig.add_subplot(gs[2 * i + 2, 1])
    y_lo, y_hi, x0, panel_top, panel_bottom = plot_zoom(
        fig,
        ax_zoom,
        plot_tree,
        is_pos,
        info,
        zoom["clade_root"],
        zoom["extra_tip"],
        zoom["extra_path"],
        zoom["n_seq"],
        zoom["label"],
        zoom["bar_gap_pt"],
    )
    add_zoom_links(
        fig,
        ax_main,
        ax_zoom,
        x0,
        y_lo,
        y_hi,
        zoom["extra_tip"].y,
        panel_top,
        panel_bottom,
    )
add_legend(
    fig.add_subplot(gs[0, 1]),
    key_sizes(max(v["n"] for v in info.values())),
    key_sizes(max(z["max_n"] for z in zooms)),
)

# panel letter of the tree and the tables (panels b and c) and panel d stacked on the right
top_h_pt = TOP_HEIGHT_IN * 72
fig_h_pt = FIG_HEIGHT_IN * 72
fig.text(
    LETTER_X_IN / FIG_WIDTH_IN,
    top_frac(TABLE_TOP),
    "a",
    fontsize=LETTER_SIZE,
    fontweight="bold",
    ha="left",
    va="top",
)
tables_height_pt = sum(h for _, h in tables)
d_height_pt = EFFECTS_HEIGHT_IN * 72
available_pt = top_h_pt * (TABLE_TOP - GRID["bottom"])
n_gaps = len(tables)  # between b and c, and between c and d
needed_pt = tables_height_pt + d_height_pt + n_gaps * TABLE_GAP_PT
if needed_pt > available_pt:
    raise ValueError(
        f"Figure is too short for panels b, c and d: they need {needed_pt:.0f} pt with the "
        f"least gaps but figure.height_in gives {available_pt:.0f} pt"
    )
table_gap_pt = (available_pt - tables_height_pt - d_height_pt) / n_gaps  # spread evenly
print(
    f"  Panels b-d: heights {[round(h) for _, h in tables]} and {d_height_pt:.0f} pt, "
    f"gap {table_gap_pt:.0f} pt ({available_pt - needed_pt:.0f} pt to spare over the least gaps)"
)
y_top_pt = IC50_HEIGHT_IN * 72 + top_h_pt * TABLE_TOP  # from the figure bottom
for (items, height), name in zip(tables, ("panel b", "panel c")):
    ax_table = fig.add_axes(
        [
            TABLE_LEFT_IN / FIG_WIDTH_IN,
            (y_top_pt - height) / fig_h_pt,
            TABLE_WIDTH_PT / 72 / FIG_WIDTH_IN,
            height / fig_h_pt,
        ]
    )
    draw_table(ax_table, items, TABLE_WIDTH_PT, height)
    check_text_fits(fig, ax_table, name)
    y_top_pt -= height + table_gap_pt

# panel d under panels b and c: distributions of the mutation effects on each phenotype,
# with a column of facets per phenotype (titles above) and a row per branch class (names
# to the right)
effects = spike_stats["effects"]
n_cols = len(effects)
titles = fig_cfg["effect_titles"]
missing = [e["phenotype"] for e in effects if e["phenotype"] not in titles]
if missing:
    raise ValueError(f"figure.effect_titles has no title for the phenotypes {missing}")
d_top_in = y_top_pt / 72
d_bottom_in = d_top_in - EFFECTS_HEIGHT_IN
d_left_in = TABLE_LEFT_IN
d_width_in = TABLE_WIDTH_PT / 72
# the facets share the width of the panel with the y axis and the strips; the headings may
# be as wide as a facet plus the gap to the next one (less the least space between them),
# so the titles are wrapped to that
axes_w_in = (
    d_width_in
    - EFFECTS_LEFT_IN
    - EFFECTS_STRIP_GAP_IN
    - EFFECTS_STRIP_IN
    - (n_cols - 1) * EFFECTS_GAP_IN
) / n_cols
axes_h_in = (
    EFFECTS_HEIGHT_IN - EFFECTS_TOP_PAD_IN - EFFECTS_BOTTOM_IN - EFFECTS_ROW_GAP_IN
) / 2
if axes_w_in <= 0 or axes_h_in <= 0:
    raise ValueError("Figure is too small for the panel of mutation effects")
heading_w_in = axes_w_in + EFFECTS_GAP_IN - EFFECTS_HEADING_GAP_IN
wrapped_titles = {
    phenotype: wrap_to_width(fig, title, EFFECT_TITLE_SIZE, heading_w_in, "bold")
    for phenotype, title in titles.items()
}
for effect in effects:
    p_text = effect_headings(effect, titles)[1]
    if text_width_in(fig, p_text, EFFECT_TEXT_SIZE) > heading_w_in:
        raise ValueError(f"{p_text!r} is wider than a facet of panel d")
xlabel_w_in = max(
    text_width_in(fig, line, EFFECT_LABEL_SIZE) for line in EFFECT_XLABEL.split("\n")
)
if xlabel_w_in > d_width_in:
    raise ValueError("The x label of panel d is wider than the panel")
facets_left_in = d_left_in + EFFECTS_LEFT_IN
facets_right_in = facets_left_in + n_cols * axes_w_in + (n_cols - 1) * EFFECTS_GAP_IN
print(
    f"  Effect facets: {axes_w_in:.2f} x {axes_h_in:.2f} in in a panel d that is "
    f"{d_width_in:.2f} x {EFFECTS_HEIGHT_IN:.2f} in"
)
gs_effects = fig.add_gridspec(
    nrows=2,
    ncols=n_cols,
    left=facets_left_in / FIG_WIDTH_IN,
    right=facets_right_in / FIG_WIDTH_IN,
    bottom=(d_bottom_in + EFFECTS_BOTTOM_IN) / FIG_HEIGHT_IN,
    top=(d_top_in - EFFECTS_TOP_PAD_IN) / FIG_HEIGHT_IN,
    wspace=EFFECTS_GAP_IN / axes_w_in,
    hspace=EFFECTS_ROW_GAP_IN / axes_h_in,
)
axes_effects = gs_effects.subplots(sharex="col", sharey="all", squeeze=False)
plot_effect_distributions(
    axes_effects, axes_w_in, axes_h_in, effects, wrapped_titles, pos_label, neg_label
)
check_effect_text_fits(fig, axes_effects, d_left_in)
fig.text(
    d_left_in / FIG_WIDTH_IN,
    d_top_in / FIG_HEIGHT_IN,
    "d",
    fontsize=LETTER_SIZE,
    fontweight="bold",
    ha="left",
    va="top",
)
fig.text(  # one axis title for all the facets, centered on them
    (d_left_in + EFFECTS_YLABEL_X_IN) / FIG_WIDTH_IN,
    (d_bottom_in + EFFECTS_BOTTOM_IN + axes_h_in + EFFECTS_ROW_GAP_IN / 2)
    / FIG_HEIGHT_IN,
    EFFECT_YLABEL,
    rotation=90,
    ha="center",
    va="center",
    fontsize=EFFECT_LABEL_SIZE,
)
fig.text(
    (facets_left_in + facets_right_in) / 2 / FIG_WIDTH_IN,
    (d_bottom_in + EFFECTS_XLABEL_Y_IN) / FIG_HEIGHT_IN,
    EFFECT_XLABEL,
    ha="center",
    va="bottom",
    fontsize=EFFECT_LABEL_SIZE,
)
for effect in effects:
    print(
        f"  Panel d, {effect['phenotype']}: {len(effect['pos_values'])} {pos_label} "
        f"vs. {len(effect['neg_values'])} {neg_label} occurrences, "
        f"Mann-Whitney P = {effect['mw_p']:.3g}"
    )

if show_experiments:
    # panel e at the bottom: IC50s of the neutralization curves, with a note below
    key_bottom_in, plot_center_in, titles_top_in, ic50_right_in, key_right_in = (
        plot_ic50_panel(
            fig,
            ic50_rows,
            ic50_groups,
            neutcurve_cfg["assays"],
            ic50_units,
            ic50_inverse_assays,
        )
    )
    ic50_title = (
        fig.text(  # title of panel e, centered over the plot (names and facets)
            plot_center_in / FIG_WIDTH_IN,
            (titles_top_in + IC50_TITLE_GAP_IN) / FIG_HEIGHT_IN,
            IC50_TITLE,
            fontsize=TABLE_TITLE_SIZE,
            fontweight="bold",
            ha="center",
            va="bottom",
        )
    )
    fig.canvas.draw()
    title_top_in = ic50_title.get_window_extent(fig.canvas.get_renderer()).y1 / fig.dpi
    print(
        f"  Panel e: title {IC50_HEIGHT_IN - title_top_in:.3f} in below the top of its row "
        f"(margin {IC50_TOP_MARGIN_IN} in)"
    )
    if title_top_in > IC50_HEIGHT_IN - IC50_TOP_MARGIN_IN + 0.005:
        raise ValueError(
            "The title of panel e is too close to the top of its row; increase IC50_TOP_PAD_IN "
            "(and figure.ic50_height_in)"
        )
    fig.text(  # the letter is level with the top of the title
        LETTER_X_IN / FIG_WIDTH_IN,
        title_top_in / FIG_HEIGHT_IN,
        "e",
        fontsize=LETTER_SIZE,
        fontweight="bold",
        ha="left",
        va="top",
    )
    note_right_in = 0.0
    if ic50_note:
        note_text = textwrap.fill(" ".join(ic50_note), IC50_NOTE_WRAP_CHARS)
        note_w_in = max(
            text_width_in(fig, line, TABLE_NOTE_SIZE) for line in note_text.split("\n")
        )
        if IC50_LEFT_PAD_IN + note_w_in > FIG_WIDTH_IN - IC50_RIGHT_MARGIN_IN:
            raise ValueError("The note below panel e is wider than the figure")
        note = fig.text(
            IC50_LEFT_PAD_IN / FIG_WIDTH_IN,
            (key_bottom_in - IC50_NOTE_GAP_IN) / FIG_HEIGHT_IN,
            note_text,
            ha="left",
            va="top",
            fontsize=TABLE_NOTE_SIZE,
            color=NOTE_COLOR,
        )
        fig.canvas.draw()
        note_box = note.get_window_extent(fig.canvas.get_renderer())
        note_bottom_in, note_right_in = note_box.y0 / fig.dpi, note_box.x1 / fig.dpi
        if note_bottom_in < 0:
            raise ValueError(
                f"The note below panel e is {-note_bottom_in:.2f} in below the bottom of the "
                "figure; increase IC50_BOTTOM_IN (and figure.ic50_height_in)"
            )

    # panel f, to the right of panel e: the binding curves of hDPP4 to cell-surface spikes
    bind_left_in = ic50_right_in + BIND_GAP_IN
    if max(key_right_in, note_right_in) > bind_left_in:
        raise ValueError(
            f"The key or the note of panel e ends at {max(key_right_in, note_right_in):.2f} in, "
            f"right of the start of panel f ({bind_left_in:.2f} in)"
        )
    plot_binding_panel(
        fig, bind_curves, bind_left_in, titles_top_in, title_top_in, binding_cfg
    )

fig.savefig(out_svg, format="svg", metadata=SVG_METADATA)
plt.close(fig)
print(f"Wrote figure to {out_svg}")
