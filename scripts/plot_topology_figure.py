"""Plot how the spike vs. non-spike mutation comparison depends on the tree used to count.

One panel per tree listed in ``topology_figure.panels`` of the config, each the same table
as panel c of the main tree figure: nonsynonymous and synonymous mutation counts in spike
and in the other genes, split by branch class, with the ratio of the two odds ratios and the
one-sided P-value that the odds ratio is higher in spike.

Every tree in the figure counts its mutations over the identical alignment and differs only
in the topology the mutations are counted on, so reading across the panels isolates the
effect of the phylogeny. ``topology_distances.py`` checks that the alignments really are
identical and measures how far apart the topologies are; its table is summarized in the
footer, because the figure only means something if the topologies genuinely differ.

The table-drawing code is deliberately a self-contained copy of the equivalent code in
``plot_tree_figure.py`` rather than a shared import.
"""

import json
import math

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import pandas as pd

from matplotlib.patches import Rectangle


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

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
fig_cfg = snakemake.params.topology_figure
branch_cfg = snakemake.params.branch_class
stats_paths = list(snakemake.input.stats)
distances_tsv = snakemake.input.distances
out_svg = snakemake.output.svg

panels = list(fig_cfg["panels"])
if len(panels) != len(stats_paths):
    raise ValueError(
        f"{len(panels)} panels in topology_figure but {len(stats_paths)} stats files"
    )
if len(panels) < 2:
    raise ValueError("topology_figure.panels needs at least two trees to compare")
for panel in panels:
    missing = {"tree", "title", "subtitle"} - set(panel)
    if missing:
        raise ValueError(f"topology_figure panel {panel} is missing {sorted(missing)}")

FIG_WIDTH_IN = fig_cfg["width_in"]
PANEL_GAP_IN = fig_cfg["panel_gap_in"]
MARGIN_IN = 0.07  # left and right margins
TOP_IN = 0.05  # above the panel letters
FOOTER_GAP_IN = 0.16  # between the tables and the footer
BOTTOM_IN = 0.07

POS_COLOR = branch_cfg["positive"]["color"]
NEG_COLOR = branch_cfg["negative"]["color"]
LEGEND_BG = "#F7F7F7"
LEGEND_EDGE = "#C4C4C4"
LETTER_SIZE = 14.0
TABLE_TITLE_SIZE = 9.5
TABLE_SUBTITLE_SIZE = 7.8
TABLE_SIZE = 8.5
TABLE_NOTE_SIZE = 7.5
TABLE_ROW_PT = 14.0
TABLE_NOTE_LINE_PT = 9.8
TABLE_COL_PT = 64.0
LETTER_INDENT_PT = 19.0
ROW_INDENT_PT = 8.0
NOTE_COLOR = "#555555"
RULE_COLOR = "#333333"
FOOTER_SIZE = 7.2

PANEL_WIDTH_IN = (
    FIG_WIDTH_IN - 2 * MARGIN_IN - (len(panels) - 1) * PANEL_GAP_IN
) / len(panels)
PANEL_WIDTH_PT = PANEL_WIDTH_IN * 72
if PANEL_WIDTH_PT < 2 * TABLE_COL_PT + 60:
    raise ValueError(
        f"panels are only {PANEL_WIDTH_IN:.2f} in wide, too narrow for the two count "
        f"columns; increase topology_figure.width_in above {FIG_WIDTH_IN}"
    )

SUPERSCRIPTS = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------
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


def load_stats(path):
    """Read the summary statistics of ``analyze_mutations.py`` for a whole-genome tree."""
    with open(path) as f:
        stats = json.load(f)
    for key in ("pos", "neg", "spike_only", "groups", "interaction"):
        if key not in stats:
            raise ValueError(f"{path} has no {key!r}")
    if stats["spike_only"]:
        raise ValueError(
            f"{path} is for a spike-only tree, which has no non-spike genes to compare"
        )
    missing = [g for g in ("S", "other") if g not in stats["groups"]]
    if missing:
        raise ValueError(f"{path} has no groups {missing}")
    if stats["pos"] != branch_cfg["positive"]["value"]:
        raise ValueError(
            f"{path} is for positive class {stats['pos']!r}, but the figure uses "
            f"{branch_cfg['positive']['value']!r}"
        )
    for group in ("S", "other"):
        counts = [
            stats["groups"][group][k]
            for k in ("pos_aa", "pos_syn", "neg_aa", "neg_syn")
        ]
        if min(counts) <= 0:
            raise ValueError(
                f"{path}: group {group!r} has a zero count {counts}; ratios undefined"
            )
    return stats


def count_block(name, group, pos_label, neg_label):
    """Rows of one 2 x 2 table (nonsynonymous and synonymous counts by branch class)."""
    return {
        "name": name,
        "rows": [
            ("Nonsynonymous", [f"{group['pos_aa']:,}", f"{group['neg_aa']:,}"], False),
            ("Synonymous", [f"{group['pos_syn']:,}", f"{group['neg_syn']:,}"], False),
            (
                "Nonsyn : syn ratio",
                [f"{group['pos_ratio']:.2f}", f"{group['neg_ratio']:.2f}"],
                True,
            ),
        ],
        "note": [
            f"Odds ratio ({pos_label} ÷ {neg_label})",
            f"= {group['odds_ratio']:.2f} "
            f"(95% CI {group['or_low']:.2f}–{group['or_high']:.2f})",
        ],
    }


def layout_table(width, letter, title, subtitle, col_heads, blocks, result):
    """Lay out one panel; returns (items, height) with y measured down from the top (pt)."""
    items = []

    def text(x, y, s, size, weight="normal", ha="left", va="top", color="black"):
        items.append(
            ("text", x, y, s, {
                "fontsize": size, "fontweight": weight, "ha": ha, "va": va,
                "color": color,
            })
        )

    def line(x0, x1, y, lw, color):
        items.append(("line", x0, x1, y, {"lw": lw, "color": color}))

    y = 0.0
    text(0, y, letter, LETTER_SIZE, "bold")
    text(LETTER_INDENT_PT, y + 1, title, TABLE_TITLE_SIZE, "bold")
    y += TABLE_TITLE_SIZE * 1.3
    text(LETTER_INDENT_PT, y, subtitle, TABLE_SUBTITLE_SIZE, color=NOTE_COLOR)
    y += TABLE_SUBTITLE_SIZE * 1.45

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
                    xc, y + TABLE_ROW_PT / 2, value, TABLE_SIZE, weight, "center",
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
                    (x, height - y - h), w, h, facecolor=LEGEND_BG,
                    edgecolor=LEGEND_EDGE, linewidth=0.6, zorder=0,
                )
            )


def wrap_text(fig, text, size, max_width_in):
    """Split text into lines that each fit within ``max_width_in`` inches when drawn."""
    renderer = fig.canvas.get_renderer()

    def width_in(s):
        t = fig.text(0, 0, s, fontsize=size)
        width = t.get_window_extent(renderer).width / fig.dpi
        t.remove()
        return width

    lines, current = [], ""
    for word in text.split():
        trial = f"{current} {word}".strip()
        if current and width_in(trial) > max_width_in:
            lines.append(current)
            current = word
        else:
            current = trial
    if current:
        lines.append(current)
    if any(width_in(line) > max_width_in for line in lines):
        raise ValueError(
            f"a word of the footer is wider than the {max_width_in:.2f} in available; "
            "increase topology_figure.width_in"
        )
    return lines


def check_text_fits(fig, ax, name):
    """Raise if any text of the axes extends beyond it (a table wider than its panel)."""
    renderer = fig.canvas.get_renderer()
    limits = ax.get_window_extent(renderer)
    for t in ax.texts:
        box = t.get_window_extent(renderer)
        if box.x0 < limits.x0 - 1 or box.x1 > limits.x1 + 1:
            raise ValueError(
                f"Text {t.get_text()!r} in {name} is wider than its panel "
                f"({box.x1 - box.x0:.0f} px of {limits.x1 - limits.x0:.0f} px); "
                "increase topology_figure.width_in"
            )


# ---------------------------------------------------------------------------
# Build the panels
# ---------------------------------------------------------------------------
all_stats = [load_stats(path) for path in stats_paths]
pos_label, neg_label = all_stats[0]["pos"], all_stats[0]["neg"]
for panel, stats, path in zip(panels, all_stats, stats_paths):
    if (stats["pos"], stats["neg"]) != (pos_label, neg_label):
        raise ValueError(
            f"{path} uses branch classes {(stats['pos'], stats['neg'])}, but the first "
            f"panel uses {(pos_label, neg_label)}"
        )

col_heads = [(capitalize(pos_label), POS_COLOR), (capitalize(neg_label), NEG_COLOR)]

laid_out = []
for letter, panel, stats in zip("abcdefgh", panels, all_stats):
    interaction = stats["interaction"]
    laid_out.append(
        layout_table(
            PANEL_WIDTH_PT,
            letter,
            panel["title"],
            panel["subtitle"],
            col_heads,
            [
                count_block("Spike", stats["groups"]["S"], pos_label, neg_label),
                count_block(
                    "Non-spike genes", stats["groups"]["other"], pos_label, neg_label
                ),
            ],
            [
                ("Spike odds ratio ÷ non-spike odds ratio", False),
                (
                    f"= {interaction['ror']:.2f} (95% CI "
                    f"{interaction['ror_low']:.2f}–{interaction['ror_high']:.2f})",
                    False,
                ),
                (
                    format_p(interaction["p_greater"])
                    + " (one-sided: spike > non-spike)",
                    True,
                ),
            ],
        )
    )

table_height_pt = max(height for _, height in laid_out)

# ---------------------------------------------------------------------------
# Footer: the topologies must actually differ for the comparison to mean anything
# ---------------------------------------------------------------------------
distances = pd.read_csv(distances_tsv, sep="\t")
needed = {
    "comparison", "tree_a", "tree_b", "n_tips", "shared_splits", "rf_distance",
    "frac_shared",
}
if missing := needed - set(distances.columns):
    raise ValueError(f"{distances_tsv} lacks columns {sorted(missing)}")
between = distances[distances["comparison"] == "refined_vs_refined"]
if between.empty:
    raise ValueError(f"{distances_tsv} has no refined_vs_refined comparisons")
panel_trees = [panel["tree"] for panel in panels]
between = between[
    between["tree_a"].isin(panel_trees) & between["tree_b"].isin(panel_trees)
]
expected_pairs = len(panel_trees) * (len(panel_trees) - 1) // 2
if len(between) != expected_pairs:
    raise ValueError(
        f"{distances_tsv} has {len(between)} comparisons among {panel_trees}, "
        f"expected {expected_pairs}"
    )

n_tips = int(distances["n_tips"].iloc[0])
frac_lo, frac_hi = between["frac_shared"].min(), between["frac_shared"].max()
rf_lo, rf_hi = int(between["rf_distance"].min()), int(between["rf_distance"].max())

# mutations are counted as occurrences on branches, so the total itself depends on the
# topology: report it per panel rather than implying the panels count the same number
totals = [
    sum(
        stats["groups"][g][k]
        for g in ("S", "other")
        for k in ("pos_aa", "pos_syn", "neg_aa", "neg_syn")
    )
    for stats in all_stats
]
totals_text = "; ".join(
    f"{panel['title'].lower()} {total:,}" for panel, total in zip(panels, totals)
)

footer_text = (
    f"Every panel counts mutations over the same alignment of the same {n_tips:,} genomes, "
    "and differs only in the phylogeny they are counted on. Mutations are counted as "
    "occurrences on branches, so the total itself depends on the topology: "
    f"{totals_text} (coding regions). The topologies are genuinely different: pairwise they "
    f"share {100 * frac_lo:.0f}–{100 * frac_hi:.0f}% of their splits (Robinson-Foulds "
    f"distance {rf_lo:,}–{rf_hi:,} of at most {2 * (n_tips - 3):,})."
)

# the footer is wrapped to the figure width, which has to be known before the figure can be
# sized, so measure it on a scratch figure of the same width
scratch = plt.figure(figsize=(FIG_WIDTH_IN, 1))
footer_lines = wrap_text(
    scratch, footer_text, FOOTER_SIZE, FIG_WIDTH_IN - 2 * MARGIN_IN
)
plt.close(scratch)

# ---------------------------------------------------------------------------
# Draw
# ---------------------------------------------------------------------------
footer_height_in = len(footer_lines) * FOOTER_SIZE * 1.45 / 72
fig_height_in = (
    TOP_IN + table_height_pt / 72 + FOOTER_GAP_IN + footer_height_in + BOTTOM_IN
)
fig = plt.figure(figsize=(FIG_WIDTH_IN, fig_height_in))

for i, ((items, height_pt), panel) in enumerate(zip(laid_out, panels)):
    left_in = MARGIN_IN + i * (PANEL_WIDTH_IN + PANEL_GAP_IN)
    ax = fig.add_axes(
        [
            left_in / FIG_WIDTH_IN,
            1 - (TOP_IN + table_height_pt / 72) / fig_height_in,
            PANEL_WIDTH_IN / FIG_WIDTH_IN,
            (table_height_pt / 72) / fig_height_in,
        ]
    )
    draw_table(ax, items, PANEL_WIDTH_PT, table_height_pt)
    check_text_fits(fig, ax, f"panel for tree {panel['tree']!r}")

for j, line in enumerate(footer_lines):
    fig.text(
        MARGIN_IN / FIG_WIDTH_IN,
        (BOTTOM_IN + (len(footer_lines) - j - 1) * FOOTER_SIZE * 1.45 / 72)
        / fig_height_in,
        line,
        fontsize=FOOTER_SIZE,
        color=NOTE_COLOR,
        ha="left",
        va="bottom",
    )

fig.savefig(out_svg, format="svg", metadata=SVG_METADATA)

print(f"Figure is {FIG_WIDTH_IN:.2f} x {fig_height_in:.2f} in with {len(panels)} panels")
for panel, stats in zip(panels, all_stats):
    inter = stats["interaction"]
    spike, other = stats["groups"]["S"], stats["groups"]["other"]
    print(
        f"  {panel['tree']:<16} spike OR {spike['odds_ratio']:.2f}, "
        f"non-spike OR {other['odds_ratio']:.2f}, "
        f"ratio {inter['ror']:.2f}, one-sided P = {inter['p_greater']:.2g}"
    )
print(f"Wrote {out_svg}")
