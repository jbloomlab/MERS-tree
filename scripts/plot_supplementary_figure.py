"""Plot the supplementary robustness analyses of the spike vs. non-spike mutation comparison.

Both panels repeat the analysis of panel c of the main tree figure — nonsynonymous and
synonymous mutation counts in spike and in the other genes, split by branch class, with the
ratio of the two odds ratios and the one-sided P-value that the odds ratio is higher in
spike — under a different perturbation, so that every table in the figure reads the same way.

**Panel a, sensitivity to the tree topology.** One sub-table per tree listed in
``supplementary_figure.panels``. Every tree counts its mutations over the identical
alignment and differs only in the topology the mutations are counted on, so reading across
the sub-tables isolates the effect of the phylogeny. ``topology_distances.py`` checks that
the alignments really are identical and measures how far apart the topologies are; the
comparison only means something if the topologies genuinely differ, so this figure refuses to
draw unless that table covers every tree it shows.

**Panel b, sensitivity to homoplastic mutations.** The same comparison split by whether a
mutation occurs once in the tree or recurs. Recombination makes a transferred block's
mutations appear in more than one place on a single tree, so recurrence is the signature it
leaves; if recombination were generating the spike contrast, the contrast would be carried
by the recurring mutations. See ``homoplasy_stats.py``. This panel is drawn only for the
branch types in ``supplementary_figure.homoplasy_branch_types``, because the H2H split
leaves too few spike mutations to be worth showing.

The figure carries no explanatory text of its own: the legend is written in the manuscript.
Every number such a legend needs — mutation totals, how far apart the topologies are, the
odds ratios of each subset, and the confirming split on the spike-only tree — is printed to
the rule's log under "numbers for the figure legend".

The table-drawing code is deliberately a self-contained copy of the equivalent code in
``plot_tree_figure.py`` rather than a shared import.
"""

import json
import math
import sys

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import pandas as pd

from matplotlib.patches import Rectangle

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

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
fig_cfg = snakemake.params.supplementary_figure
branch_cfg = snakemake.params.branch_class
branch_type = snakemake.wildcards.branch_type
stats_paths = list(snakemake.input.stats)
distances_tsv = snakemake.input.distances
out_svg = snakemake.output.svg


def as_list(value):
    """Snakemake hands a one-element input list back as a bare string; normalize it."""
    if isinstance(value, str):
        return [value]
    return list(value)


homoplasy_paths = as_list(snakemake.input.homoplasy)
homoplasy_footer_paths = as_list(snakemake.input.homoplasy_footer)
draw_homoplasy = branch_type in fig_cfg["homoplasy_branch_types"]
if draw_homoplasy != bool(homoplasy_paths):
    raise ValueError(
        f"branch type {branch_type!r} {'is' if draw_homoplasy else 'is not'} configured "
        f"for the homoplasy panel but {len(homoplasy_paths)} stats files were given"
    )

panels = list(fig_cfg["panels"])
if len(panels) != len(stats_paths):
    raise ValueError(
        f"{len(panels)} panels in supplementary_figure but {len(stats_paths)} stats files"
    )
if len(panels) < 2:
    raise ValueError("supplementary_figure.panels needs at least two trees to compare")
for panel in panels:
    missing = {"tree", "title", "subtitle"} - set(panel)
    if missing:
        raise ValueError(f"supplementary_figure panel {panel} is missing {sorted(missing)}")

FIG_WIDTH_IN = fig_cfg["width_in"]
PANEL_GAP_IN = fig_cfg["panel_gap_in"]
MARGIN_IN = 0.07  # left and right margins
TOP_IN = 0.05  # above the first row heading
ROW_GAP_IN = 0.30  # between the bottom of one row's tables and the next row's heading
BOTTOM_IN = 0.07

POS_COLOR = branch_cfg["positive"]["color"]
NEG_COLOR = branch_cfg["negative"]["color"]
LEGEND_BG = "#F7F7F7"
LEGEND_EDGE = "#C4C4C4"
LETTER_SIZE = 14.0
ROW_TITLE_SIZE = 11.0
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

N_SUB = len(panels)  # sub-tables per row; both rows have the same number
PANEL_WIDTH_IN = (
    FIG_WIDTH_IN - 2 * MARGIN_IN - (N_SUB - 1) * PANEL_GAP_IN
) / N_SUB
PANEL_WIDTH_PT = PANEL_WIDTH_IN * 72
if PANEL_WIDTH_PT < 2 * TABLE_COL_PT + 60:
    raise ValueError(
        f"sub-tables are only {PANEL_WIDTH_IN:.2f} in wide, too narrow for the two count "
        f"columns; increase supplementary_figure.width_in above {FIG_WIDTH_IN}"
    )

ROW_HEADING_IN = LETTER_SIZE * 1.5 / 72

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


def check_groups(stats, path, require_interaction=True):
    """Raise unless ``stats`` has the spike and non-spike groups with non-zero counts."""
    missing = [g for g in ("S", "other") if g not in stats["groups"]]
    if missing:
        raise ValueError(f"{path} has no groups {missing}")
    if require_interaction and "interaction" not in stats:
        raise ValueError(f"{path} has no interaction")
    for group in ("S", "other"):
        counts = [
            stats["groups"][group][k]
            for k in ("pos_aa", "pos_syn", "neg_aa", "neg_syn")
        ]
        if min(counts) <= 0:
            raise ValueError(
                f"{path}: group {group!r} has a zero count {counts}; ratios undefined"
            )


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
    if stats["pos"] != branch_cfg["positive"]["value"]:
        raise ValueError(
            f"{path} is for positive class {stats['pos']!r}, but the figure uses "
            f"{branch_cfg['positive']['value']!r}"
        )
    check_groups(stats, path)
    return stats


def load_homoplasy(path, subset_keys):
    """Read ``homoplasy_stats.py`` output and check it holds the subsets the figure wants."""
    with open(path) as f:
        stats = json.load(f)
    for key in ("pos", "neg", "subsets", "n_distinct_mutations", "n_homoplastic_distinct"):
        if key not in stats:
            raise ValueError(f"{path} has no {key!r}")
    missing = [k for k in subset_keys if k not in stats["subsets"]]
    if missing:
        raise ValueError(f"{path} has no subsets {missing}")
    if stats["pos"] != branch_cfg["positive"]["value"]:
        raise ValueError(
            f"{path} is for positive class {stats['pos']!r}, but the figure uses "
            f"{branch_cfg['positive']['value']!r}"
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


def result_box(interaction):
    """The grey summary box: the ratio of the two odds ratios and its one-sided P."""
    return [
        ("Spike odds ratio ÷ non-spike odds ratio", False),
        (
            f"= {interaction['ror']:.2f} (95% CI "
            f"{interaction['ror_low']:.2f}–{interaction['ror_high']:.2f})",
            False,
        ),
        (
            format_p(interaction["p_greater"]) + " (one-sided: spike > non-spike)",
            True,
        ),
    ]


def layout_table(width, title, subtitle, col_heads, blocks, result):
    """Lay out one sub-table; returns (items, height) with y measured down from the top (pt).

    The panel letter is not drawn here: a whole row of sub-tables shares one letter, which
    is drawn above the row by ``draw_row_heading``.
    """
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
    text(0, y, title, TABLE_TITLE_SIZE, "bold")
    y += TABLE_TITLE_SIZE * 1.3
    text(0, y, subtitle, TABLE_SUBTITLE_SIZE, color=NOTE_COLOR)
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
                "increase supplementary_figure.width_in"
            )


# ---------------------------------------------------------------------------
# Panel a: one sub-table per topology
# ---------------------------------------------------------------------------
all_stats = [load_stats(path) for path in stats_paths]
pos_label, neg_label = all_stats[0]["pos"], all_stats[0]["neg"]
for panel, stats, path in zip(panels, all_stats, stats_paths):
    if (stats["pos"], stats["neg"]) != (pos_label, neg_label):
        raise ValueError(
            f"{path} uses branch classes {(stats['pos'], stats['neg'])}, but the first "
            f"sub-table uses {(pos_label, neg_label)}"
        )

col_heads = [(capitalize(pos_label), POS_COLOR), (capitalize(neg_label), NEG_COLOR)]

topology_tables = [
    layout_table(
        PANEL_WIDTH_PT,
        panel["title"],
        panel["subtitle"],
        col_heads,
        [
            count_block("Spike", stats["groups"]["S"], pos_label, neg_label),
            count_block(
                "Non-spike genes", stats["groups"]["other"], pos_label, neg_label
            ),
        ],
        result_box(stats["interaction"]),
    )
    for panel, stats in zip(panels, all_stats)
]

# ---------------------------------------------------------------------------
# Panel b: one sub-table per homoplasy subset
# ---------------------------------------------------------------------------
subset_keys = list(fig_cfg["homoplasy_subsets"])
homoplasy_tables = []
homoplasy_stats = None
if draw_homoplasy:
    if len(subset_keys) != N_SUB:
        raise ValueError(
            f"{len(subset_keys)} homoplasy subsets but {N_SUB} sub-tables per row; "
            "the two rows must have the same number of columns"
        )
    homoplasy_stats = load_homoplasy(homoplasy_paths[0], subset_keys)
    if (homoplasy_stats["pos"], homoplasy_stats["neg"]) != (pos_label, neg_label):
        raise ValueError(
            f"{homoplasy_paths[0]} uses branch classes "
            f"{(homoplasy_stats['pos'], homoplasy_stats['neg'])}, but panel a uses "
            f"{(pos_label, neg_label)}"
        )
    for key in subset_keys:
        subset = homoplasy_stats["subsets"][key]
        check_groups(subset, f"{homoplasy_paths[0]} subset {key!r}")
        homoplasy_tables.append(
            layout_table(
                PANEL_WIDTH_PT,
                subset["title"],
                f"{subset['n_coding']:,} {subset['subtitle']}",
                col_heads,
                [
                    count_block("Spike", subset["groups"]["S"], pos_label, neg_label),
                    count_block(
                        "Non-spike genes",
                        subset["groups"]["other"],
                        pos_label,
                        neg_label,
                    ),
                ],
                result_box(subset["interaction"]),
            )
        )

rows = [("a", fig_cfg["topology_title"], topology_tables)]
if draw_homoplasy:
    rows.append(("b", fig_cfg["homoplasy_title"], homoplasy_tables))
# a lone row needs no letter: there is nothing to distinguish it from
if len(rows) == 1:
    rows = [(None, title, tables) for _, title, tables in rows]

row_heights_pt = [max(h for _, h in tables) for _, _, tables in rows]

# ---------------------------------------------------------------------------
# Topology distances: panel a is only meaningful if the topologies really differ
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
# topology: report it per sub-table rather than implying they count the same number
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

# ---------------------------------------------------------------------------
# Numbers for the figure legend
#
# The figure itself carries no explanatory text; the legend is written in the manuscript.
# Everything such a legend needs is printed here so it does not have to be recovered by
# reading the SVG or re-deriving it by hand.
# ---------------------------------------------------------------------------
print()
print("=== numbers for the figure legend ===")
print(f"panel a: {n_tips:,} genomes, the same alignment in every sub-table")
for panel, total in zip(panels, totals):
    print(f"  {panel['title']:<24} {total:>7,} coding mutations counted")
print(
    f"  topologies share {100 * frac_lo:.0f}-{100 * frac_hi:.0f}% of their splits "
    f"(Robinson-Foulds {rf_lo:,}-{rf_hi:,} of at most {2 * (n_tips - 3):,})"
)
if draw_homoplasy:
    hom = homoplasy_stats
    n_dist = hom["n_distinct_mutations"]
    n_hom = hom["n_homoplastic_distinct"]
    print(
        f"panel b: {n_dist:,} distinct nucleotide mutations, of which {n_hom:,} "
        f"({100 * n_hom / n_dist:.0f}%) occur on more than one branch"
    )
    for key in subset_keys:
        subset = hom["subsets"][key]
        print(
            f"  {key:<16} spike OR {subset['groups']['S']['odds_ratio']:.2f}, "
            f"non-spike OR {subset['groups']['other']['odds_ratio']:.2f}, "
            f"{100 * subset['aa_frac']:.0f}% nonsynonymous, "
            f"{100 * subset['terminal_frac']:.0f}% on terminal branches"
        )
    if homoplasy_footer_paths:
        with open(homoplasy_footer_paths[0]) as f:
            footer_stats = json.load(f)
        fs = footer_stats["subsets"]
        print(
            "  confirmation on the spike-only tree: spike OR "
            f"{fs['non_homoplastic']['groups']['S']['odds_ratio']:.2f} "
            f"({format_p(fs['non_homoplastic']['groups']['S']['fisher_p'])}) when a "
            f"mutation occurs once, {fs['homoplastic']['groups']['S']['odds_ratio']:.2f} "
            f"({format_p(fs['homoplastic']['groups']['S']['fisher_p'])}) when it recurs"
        )
print()

# ---------------------------------------------------------------------------
# Draw
# ---------------------------------------------------------------------------
rows_height_in = sum(
    ROW_HEADING_IN + height_pt / 72 for height_pt in row_heights_pt
) + (len(rows) - 1) * ROW_GAP_IN
fig_height_in = TOP_IN + rows_height_in + BOTTOM_IN
fig = plt.figure(figsize=(FIG_WIDTH_IN, fig_height_in))


def from_top(inches):
    """Figure-fraction y of a point ``inches`` below the top of the figure."""
    return 1 - inches / fig_height_in


y_in = TOP_IN
for (letter, row_title, tables), height_pt in zip(rows, row_heights_pt):
    if letter:
        fig.text(
            MARGIN_IN / FIG_WIDTH_IN,
            from_top(y_in),
            letter,
            fontsize=LETTER_SIZE,
            fontweight="bold",
            ha="left",
            va="top",
        )
    fig.text(
        (MARGIN_IN + (LETTER_INDENT_PT / 72 if letter else 0)) / FIG_WIDTH_IN,
        from_top(y_in + 0.01),
        row_title,
        fontsize=ROW_TITLE_SIZE,
        fontweight="bold",
        ha="left",
        va="top",
    )
    y_in += ROW_HEADING_IN
    for i, (items, _) in enumerate(tables):
        left_in = MARGIN_IN + i * (PANEL_WIDTH_IN + PANEL_GAP_IN)
        ax = fig.add_axes(
            [
                left_in / FIG_WIDTH_IN,
                from_top(y_in + height_pt / 72),
                PANEL_WIDTH_IN / FIG_WIDTH_IN,
                (height_pt / 72) / fig_height_in,
            ]
        )
        draw_table(ax, items, PANEL_WIDTH_PT, height_pt)
        check_text_fits(fig, ax, f"sub-table {i + 1} of row {letter or row_title!r}")
    y_in += height_pt / 72 + ROW_GAP_IN

fig.savefig(out_svg, format="svg", metadata=SVG_METADATA)

print(
    f"Figure is {FIG_WIDTH_IN:.2f} x {fig_height_in:.2f} in with {len(rows)} "
    f"row(s) of {N_SUB} sub-tables"
)
for panel, stats in zip(panels, all_stats):
    inter = stats["interaction"]
    spike, other = stats["groups"]["S"], stats["groups"]["other"]
    print(
        f"  a: {panel['tree']:<16} spike OR {spike['odds_ratio']:.2f}, "
        f"non-spike OR {other['odds_ratio']:.2f}, "
        f"ratio {inter['ror']:.2f}, one-sided P = {inter['p_greater']:.2g}"
    )
if draw_homoplasy:
    for key in subset_keys:
        subset = homoplasy_stats["subsets"][key]
        inter = subset["interaction"]
        spike, other = subset["groups"]["S"], subset["groups"]["other"]
        print(
            f"  b: {key:<16} spike OR {spike['odds_ratio']:.2f}, "
            f"non-spike OR {other['odds_ratio']:.2f}, "
            f"ratio {inter['ror']:.2f}, one-sided P = {inter['p_greater']:.2g}"
        )
print(f"Wrote {out_svg}")
