"""Analyze mutation tallies on classified vs. unclassified branches.

The same analysis runs over either the H2H or human classification: the rule
``analyze_mutations`` in the ``Snakefile`` is wildcarded on ``branch_type`` and
this script reads ``snakemake.wildcards.branch_type`` to pick the (positive,
negative) class labels — ``("H2H", "non-H2H")`` or ``("human", "non-human")``.
See ``README.md`` for the conceptual overview.
"""

import collections
import json
import math
import re
import sys
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from Bio import Phylo
from numpy.linalg import LinAlgError
from scipy import stats as scipy_stats
from scipy.stats.contingency import odds_ratio
from statsmodels.stats.multitest import multipletests
from statsmodels.tools.sm_exceptions import ConvergenceWarning, PerfectSeparationError

sys.stderr = sys.stdout = open(snakemake.log[0], "w")


SPIKE_CDS = "S"
# fixed SVG metadata: no creation date, and a fixed Creator so that the matplotlib
# version is not written into the file (it would change the SVG on every upgrade)
SVG_METADATA = {"Date": None, "Creator": "matplotlib"}
AA_MUT_RE = re.compile(r"^([A-Z\*])(\d+)([A-Z\*])$")

# histogram bins of `plot_effect_pyramids`: `_N_BINS // 2` on each side of a bin
# centered on zero, so an even value gives one bin more than asked for
_N_BINS = 31


def parse_aa_mut(mut_str):
    """Parse 'Q833R' -> (wt='Q', site=833, mutant='R'). Raises on bad input."""
    m = AA_MUT_RE.match(mut_str)
    if m is None:
        raise ValueError(f"Cannot parse amino acid mutation string: {mut_str!r}")
    return m.group(1), int(m.group(2)), m.group(3)


class MutationScorer:
    """Score lists of mutations based on measured per-mutation effects.

    Parameters
    ----------
    mutation_effects_df : pandas.DataFrame
        Must have columns `protein`, `protein_site`, `wildtype`, `mutant`, `effect`.
    """

    def __init__(self, mutation_effects_df):
        df = mutation_effects_df[
            ["protein", "protein_site", "wildtype", "mutant", "effect"]
        ].dropna()
        assert len(df) == len(
            df[["protein", "protein_site", "mutant"]].drop_duplicates()
        ), "Duplicate (protein, protein_site, mutant) entries in mutation effects"
        assert len(df[["protein", "protein_site"]].drop_duplicates()) == len(
            df[["protein", "protein_site", "wildtype"]].drop_duplicates()
        ), "Inconsistent wildtype for same (protein, protein_site)"
        self.wts = (
            df.drop_duplicates(subset=["protein", "protein_site"])
            .set_index(["protein", "protein_site"])["wildtype"]
            .to_dict()
        )
        self.effects = {}
        for (protein, site), site_df in df.groupby(["protein", "protein_site"]):
            self.effects[(protein, site)] = site_df.set_index("mutant")[
                "effect"
            ].to_dict()
        for (protein, site), wt in self.wts.items():
            assert (
                wt not in self.effects[(protein, site)]
                or self.effects[(protein, site)][wt] == 0
            )
            self.effects[(protein, site)][wt] = 0.0

    def single_mut_effect(self, wt, site, mutant):
        """Effect of branch mutation wt->mutant at site, or None if not measurable."""
        key = (SPIKE_CDS, site)
        if key not in self.effects:
            return None
        if wt not in self.effects[key] or mutant not in self.effects[key]:
            return None
        return self.effects[key][mutant] - self.effects[key][wt]


def tree_nt_mut_counts(tree_path, nt_muts_path):
    """Counter of nt mutations across all non-root branches of the tree."""
    tree = Phylo.read(tree_path, "newick")
    root_name = tree.root.name
    all_nodes = {clade.name for clade in tree.find_clades()}
    with open(nt_muts_path) as f:
        nodes = json.load(f)["nodes"]
    counts = collections.Counter()
    for n in all_nodes:
        if n == root_name:
            continue
        counts.update(nodes[n].get("muts", []))
    return counts, root_name


def validate_tsv_against_tree(df, tree_path, nt_muts_path):
    tree_counts, root_name = tree_nt_mut_counts(tree_path, nt_muts_path)
    tsv_counts = collections.Counter(df["nt_mutation"])
    if tsv_counts == tree_counts:
        print(
            f"Validation OK: TSV matches tree (root {root_name!r} excluded). "
            f"{sum(tsv_counts.values())} total mutations across "
            f"{len(tsv_counts)} distinct nt mutations."
        )
        return
    only_tsv = tsv_counts - tree_counts
    only_tree = tree_counts - tsv_counts
    raise ValueError(
        "TSV nt-mutation counts disagree with non-root tree branches.\n"
        f"  in TSV but not tree (sample): {dict(list(only_tsv.items())[:10])}\n"
        f"  in tree but not TSV (sample): {dict(list(only_tree.items())[:10])}"
    )


def cds_order(aa_muts_path):
    with open(aa_muts_path) as f:
        ann = json.load(f)["annotations"]
    return [name for name in ann if name != "nuc"]


def classify_row(cds_field, aa_field):
    """Per-row class, counting a mutation in overlapping CDSs as amino-acid changing.

    A nucleotide site can lie in two CDSs (in MERS-CoV: N/ORF8b, ORF4a/ORF4b and the
    orf1b/S boundary), in which case the ``CDS`` and ``aa_mutation`` fields hold one
    comma-separated entry per CDS, in the same order. The row is amino-acid changing
    if the mutation changes the protein in *any* of those CDSs, and is attributed to
    the first CDS in which it does so (so the change is counted in the CDS where it
    actually occurs). A row that is synonymous in every CDS is attributed to the first.

    Returns (cds, klass) where klass in {"aa", "synonymous", "noncoding"}.
    """
    if cds_field == "noncoding":
        return "noncoding", "noncoding"
    cds_entries = cds_field.split(",")
    aa_entries = aa_field.split(",")
    if len(cds_entries) != len(aa_entries):
        raise ValueError(
            f"CDS field {cds_field!r} and aa field {aa_field!r} have different "
            "numbers of comma-separated entries"
        )
    for cds, aa in zip(cds_entries, aa_entries):
        if ":" in aa:
            return cds, "aa"
    return cds_entries[0], "synonymous"


def aa_position(aa_string):
    m = AA_MUT_RE.match(aa_string)
    return int(m.group(2)) if m else -1


def fmt_table(headers, rows):
    """Plain aligned text table (left-align col 0, right-align rest)."""
    cols = [list(headers)] + [list(r) for r in rows]
    widths = [max(len(str(c[i])) for c in cols) for i in range(len(headers))]
    aligns = ["<"] + [">"] * (len(headers) - 1)

    def fmt_row(r):
        return "  ".join(f"{str(v):{a}{w}}" for v, a, w in zip(r, aligns, widths))

    out = [fmt_row(headers), fmt_row(["-" * w for w in widths])]
    out.extend(fmt_row(r) for r in rows)
    return "\n".join(out)


def _ratio(num, den):
    if den == 0 and num == 0:
        return float("nan")
    if den == 0:
        return float("inf")
    return num / den


def _fmt_ratio(r):
    if math.isnan(r):
        return "nan"
    if math.isinf(r):
        return "inf"
    return f"{r:.3f}"


def _fmt_or(x):
    if math.isnan(x):
        return "nan"
    if math.isinf(x):
        return "inf"
    return f"{x:.2f}"


def _fmt_ci(low, high):
    return f"{_fmt_or(low)}–{_fmt_or(high)}"


def _fmt_p(p):
    if math.isnan(p):
        return "nan"
    if p == 0:
        return "0"
    if p < 1e-3:
        return f"{p:.2g}"
    return f"{p:.3g}"


def _fmt_p_sci(p):
    """P-value as matplotlib mathtext scientific notation with 1 significant figure."""
    if math.isnan(p):
        return "nan"
    if p == 0:
        return r"$P = 0$"
    exp = math.floor(math.log10(abs(p)))
    mantissa = round(p / 10**exp)
    if mantissa == 10:
        mantissa, exp = 1, exp + 1
    if mantissa == 1:
        return rf"$P = 10^{{{exp}}}$"
    return rf"$P = {mantissa} \times 10^{{{exp}}}$"


def fisher_2x2(a, b, c, d):
    """Run Fisher exact + conditional OR/CI on the 2x2 [[a, b], [c, d]].

    Returns (ratio_top, ratio_bottom, OR, OR_low, OR_high, p). Zero cells are
    handled without raising: ratios may be 0/inf/nan, and OR/CI bounds may be
    0/inf as scipy reports them.
    """
    table = [[int(a), int(b)], [int(c), int(d)]]
    _, p = scipy_stats.fisher_exact(table, alternative="two-sided")
    res = odds_ratio(table, kind="conditional")
    or_ = float(res.statistic)
    try:
        ci = res.confidence_interval(confidence_level=0.95)
        or_low, or_high = float(ci.low), float(ci.high)
    except Exception:
        or_low, or_high = float("nan"), float("nan")
    return _ratio(a, b), _ratio(c, d), or_, or_low, or_high, float(p)


def group_stats(pos_aa, pos_syn, neg_aa, neg_syn):
    """Counts plus the Fisher exact test of aa vs. synonymous on pos vs. neg branches.

    The result is a dict of plain numbers that is written to the stats JSON read by
    ``plot_tree_figure.py``. ``odds_ratio`` is the conditional maximum-likelihood odds
    ratio from ``scipy.stats.contingency.odds_ratio`` (the estimate its confidence
    interval belongs to), which is close to but not exactly the ratio of the sample
    ratios ``pos_ratio`` / ``neg_ratio`` that is reported alongside it.
    """
    r_pos, r_neg, or_, or_low, or_high, p = fisher_2x2(pos_aa, pos_syn, neg_aa, neg_syn)
    return {
        "pos_aa": int(pos_aa),
        "pos_syn": int(pos_syn),
        "neg_aa": int(neg_aa),
        "neg_syn": int(neg_syn),
        "pos_ratio": r_pos,
        "neg_ratio": r_neg,
        "odds_ratio": or_,
        "or_low": or_low,
        "or_high": or_high,
        "fisher_p": p,
    }


def bh_adjust(pvals):
    """BH (FDR) adjusted q-values for a list of p-values."""
    pvals = list(pvals)
    if not pvals:
        return []
    return list(multipletests(pvals, method="fdr_bh")[1])


def _woolf_interaction(s_table, o_table):
    """Woolf homogeneity test on log-OR difference between two 2x2 tables.

    Adds 0.5 to all four cells (Haldane-Anscombe) when any cell is zero.
    """

    def prep(t):
        if any(c == 0 for row in t for c in row):
            return [[c + 0.5 for c in row] for row in t]
        return [[float(c) for c in row] for row in t]

    def log_or_var(t):
        a, b = t[0]
        c, d = t[1]
        return math.log((a * d) / (b * c)), 1 / a + 1 / b + 1 / c + 1 / d

    log_s, var_s = log_or_var(prep(s_table))
    log_o, var_o = log_or_var(prep(o_table))
    diff = log_s - log_o
    se = math.sqrt(var_s + var_o)
    z = diff / se
    p = float(2 * scipy_stats.norm.sf(abs(z)))
    return {
        "ror": math.exp(diff),
        "ror_low": math.exp(diff - 1.96 * se),
        "ror_high": math.exp(diff + 1.96 * se),
        "p": p,
        "p_greater": float(scipy_stats.norm.sf(z)),
        "method": "woolf",
    }


def interaction_test(coding_df, pos, neg):
    """Test branch_type x cds_group (S/other) interaction on aa probability.

    Primary: logistic regression likelihood-ratio test. Falls back to Woolf's
    homogeneity test on the two 2x2 tables if the logit fit fails to converge
    or hits perfect separation.

    Returns dict with keys: ror, ror_low, ror_high, p (two-sided), p_greater
    (one-sided P that the spike odds ratio is greater), method.
    """
    cdf = coding_df.copy()
    cdf["cds_group"] = cdf["_cds"].where(cdf["_cds"] == SPIKE_CDS, other="other")
    cdf["is_aa"] = (cdf["_class"] == "aa").astype(int)

    def two_by_two(group_df):
        h = group_df[group_df["branch_type"] == pos]
        n = group_df[group_df["branch_type"] == neg]
        return [
            [
                int((h["_class"] == "aa").sum()),
                int((h["_class"] == "synonymous").sum()),
            ],
            [
                int((n["_class"] == "aa").sum()),
                int((n["_class"] == "synonymous").sum()),
            ],
        ]

    s_table = two_by_two(cdf[cdf["cds_group"] == SPIKE_CDS])
    o_table = two_by_two(cdf[cdf["cds_group"] == "other"])

    try:
        with warnings.catch_warnings():
            warnings.simplefilter("error", ConvergenceWarning)
            m_full = smf.logit("is_aa ~ branch_type * cds_group", data=cdf).fit(
                disp=False
            )
            m_null = smf.logit("is_aa ~ branch_type + cds_group", data=cdf).fit(
                disp=False
            )
        interaction_name = next(n for n in m_full.params.index if ":" in n)
        coef = float(m_full.params[interaction_name])
        se = float(m_full.bse[interaction_name])
        lr = -2.0 * (m_null.llf - m_full.llf)
        p = float(scipy_stats.chi2.sf(lr, df=1))
        # one-sided P that the S odds ratio is greater than the other-CDS one: half the
        # two-sided P if the S odds ratio is the larger (ror > 1), else the complement
        # (the signed square root of the LRT statistic is standard normal under the null)
        p_greater = p / 2 if coef > 0 else 1 - p / 2
        return {
            "ror": math.exp(coef),
            "ror_low": math.exp(coef - 1.96 * se),
            "ror_high": math.exp(coef + 1.96 * se),
            "p": p,
            "p_greater": float(p_greater),
            "method": "logistic_LRT",
        }
    except (PerfectSeparationError, ConvergenceWarning, LinAlgError, ValueError) as exc:
        print(
            f"Logistic interaction fit failed ({type(exc).__name__}: {exc}); falling back to Woolf."
        )
        return _woolf_interaction(s_table, o_table)


def build_spike_aa_table(df, pos, neg):
    spike = df[(df["_cds"] == SPIKE_CDS) & (df["_class"] == "aa")].copy()
    spike["aa_mutation"] = (
        spike["aa_mutation"]
        .str.split(",", n=1)
        .str[0]
        .str.removeprefix(f"{SPIKE_CDS}:")
    )
    pivot = spike.groupby(["aa_mutation", "branch_type"]).size().unstack(fill_value=0)
    for col in (pos, neg):
        if col not in pivot.columns:
            pivot[col] = 0
    pivot = pivot[[pos, neg]]
    pivot["total"] = pivot[pos] + pivot[neg]
    pivot["_aapos"] = [aa_position(m) for m in pivot.index]
    pivot = (
        pivot.sort_values(["total", "_aapos"], ascending=[False, True])
        .drop(columns="_aapos")
        .reset_index()
    )
    return pivot


def plot_effect_pyramids(
    all_expanded,
    phenotypes_order,
    pos,
    neg,
    pos_color,
    neg_color,
    pheno_pvals,
    out_path,
):
    """Age-pyramid histograms of occurrence-weighted mutation effects by branch type.

    _N_BINS bins of equal width, middle bin centered at 0. neg extends left,
    pos extends right; each side scales independently to its own fraction maximum.
    """
    n_half = _N_BINS // 2  # bins on each side of centre

    n = len(phenotypes_order)
    fig, axes = plt.subplots(n, 1, figsize=(2.76, 2.125 * n), squeeze=False)

    for row_idx, pheno in enumerate(phenotypes_order):
        ax = axes[row_idx, 0]
        exp_pos = all_expanded.get((pheno, pos), pd.Series(dtype=float))
        exp_neg = all_expanded.get((pheno, neg), pd.Series(dtype=float))

        combined = list(pd.concat([exp_pos, exp_neg]))

        # Bin width: symmetric around 0, max |value| lands in outermost bin.
        max_abs = max((abs(v) for v in combined), default=0.0)
        w = max_abs / (n_half + 0.5) if max_abs > 0 else 0.1

        centers = np.array([k * w for k in range(-n_half, n_half + 1)])
        edges = np.array([(k - 0.5) * w for k in range(-n_half, n_half + 2)])

        pos_counts, _ = np.histogram(exp_pos, bins=edges)
        neg_counts, _ = np.histogram(exp_neg, bins=edges)

        pos_fracs = pos_counts / max(len(exp_pos), 1)
        neg_fracs = neg_counts / max(len(exp_neg), 1)

        ax.barh(centers, pos_fracs, height=w * 0.9, color=pos_color)
        ax.barh(centers, -neg_fracs, height=w * 0.9, color=neg_color)
        ax.axvline(0, color="black", linewidth=0.8, zorder=3)

        # Each side scales to its own fraction maximum.
        right_max = max(float(pos_fracs.max()), 1e-9)
        left_max = max(float(neg_fracs.max()), 1e-9)
        xlim_left = -left_max * 1.1
        xlim_right = right_max * 1.1
        ax.set_xlim(xlim_left, xlim_right)

        # Y-axis: one bin width beyond the outermost occupied bin.
        combined_counts = pos_counts + neg_counts
        nonzero = np.where(combined_counts > 0)[0]
        if len(nonzero):
            y_lo = edges[nonzero[0]] - w
            y_hi = edges[nonzero[-1] + 1] + w
        else:
            y_lo, y_hi = edges[0] - w, edges[-1] + w
        ax.set_ylim(y_lo, y_hi)

        ax.xaxis.set_major_locator(mticker.MaxNLocator(nbins=4))
        ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f"{abs(x):g}"))
        ax.yaxis.set_major_locator(mticker.MaxNLocator(nbins=4))
        ax.tick_params(labelsize=7)
        ax.set_ylabel(f"mutation effect on\n{pheno}", fontsize=9)

        # Branch-type name (bold) and count (smaller) written on each side.
        for x_pos, ha, label, n_val, color in [
            (0.03, "left", neg, len(exp_neg), neg_color),
            (0.97, "right", pos, len(exp_pos), pos_color),
        ]:
            ax.text(
                x_pos,
                0.98,
                label,
                transform=ax.transAxes,
                ha=ha,
                va="top",
                color=color,
                fontsize=9,
                fontweight="bold",
            )
            ax.text(
                x_pos,
                0.90,
                f"n = {n_val}",
                transform=ax.transAxes,
                ha=ha,
                va="top",
                color=color,
                fontsize=8,
            )

        # P-value in lower-left in scientific notation.
        p = pheno_pvals.get(pheno, float("nan"))
        ax.text(
            0.03,
            0.04,
            _fmt_p_sci(p),
            transform=ax.transAxes,
            ha="left",
            va="bottom",
            fontsize=8,
        )

    axes[-1, 0].set_xlabel("fraction of mutations", fontsize=9)
    fig.tight_layout()
    # By default matplotlib embeds the creation time and uses a random per-save salt
    # for clip-path / marker IDs, so SVGs differ between runs on identical data.
    # A fixed hash salt and no date make the SVG byte-for-byte reproducible.
    with plt.rc_context({"svg.hashsalt": "MERS-tree"}):
        fig.savefig(out_path, format="svg", bbox_inches="tight", metadata=SVG_METADATA)
    plt.close(fig)
    print(f"Wrote effect distribution plot to {out_path}")


def main():
    inp = snakemake.input
    out = snakemake.output

    wildcard = snakemake.wildcards.branch_type
    if wildcard == "h2h":
        pos, neg = "H2H", "non-H2H"
    elif wildcard == "human":
        pos, neg = "human", "non-human"
    else:
        raise ValueError(
            f"unexpected branch_type wildcard {wildcard!r}; expected 'h2h' or 'human'"
        )
    print(f"branch_type wildcard = {wildcard!r}; class labels = ({pos!r}, {neg!r})")

    df = pd.read_csv(inp.mutation_list, sep="\t", dtype=str)
    print(f"Loaded {len(df)} mutation rows from {inp.mutation_list}")

    effects_df = pd.read_csv(inp.spike_mutation_effects, sep="\t")
    effects_df["protein"] = SPIKE_CDS
    effects_df["protein_site"] = effects_df["site"]
    phenotypes = snakemake.params.spike_phenotypes  # dict: tsv_name -> display_name
    scorers = {}  # display_name -> MutationScorer
    for pheno_key, pheno_display in phenotypes.items():
        pheno_df = effects_df[effects_df["phenotype"] == pheno_key]
        scorers[pheno_display] = MutationScorer(pheno_df)
    print(f"Built scorers for phenotypes: {list(scorers)}")

    actual_labels = set(df["branch_type"].unique())
    expected_labels = {pos, neg}
    if not actual_labels <= expected_labels:
        raise ValueError(
            f"TSV {inp.mutation_list!r} branch_type column has unexpected values "
            f"{sorted(actual_labels - expected_labels)}; expected only "
            f"{sorted(expected_labels)} for wildcard {wildcard!r}"
        )

    validate_tsv_against_tree(df, inp.tree, inp.nt_muts)

    classes = df.apply(lambda r: classify_row(r["CDS"], r["aa_mutation"]), axis=1)
    df["_cds"] = [c for c, _ in classes]
    df["_class"] = [k for _, k in classes]

    branch_types = [pos, neg]
    class_keys = ["aa", "synonymous", "noncoding"]

    # Breakdown 1: branch_type x class.
    b1 = df.groupby(["branch_type", "_class"]).size().unstack(fill_value=0)
    for c in class_keys:
        if c not in b1.columns:
            b1[c] = 0
    for bt in branch_types:
        if bt not in b1.index:
            b1.loc[bt] = 0
    b1 = b1.loc[branch_types, class_keys]

    cds_list = cds_order(inp.aa_muts)
    spike_only = cds_list == [SPIKE_CDS]
    if spike_only:
        print(
            "Only S annotated as a CDS: omitting per-CDS and Spike-vs-other sections."
        )

    if not spike_only:
        # Breakdown 2: per-CDS aa/syn (+ noncoding row count).
        coding = df[df["_class"].isin(["aa", "synonymous"])]
        b2 = (
            coding.groupby(["_cds", "branch_type", "_class"])
            .size()
            .unstack(fill_value=0)
        )
        noncoding = df[df["_class"] == "noncoding"].groupby("branch_type").size()
        for bt in branch_types:
            if bt not in noncoding.index:
                noncoding.loc[bt] = 0

        # Breakdown 3: Spike vs. all other CDSs.
        other = coding[coding["_cds"] != SPIKE_CDS]
        spike_rows = coding[coding["_cds"] == SPIKE_CDS]
        b3_cats = [
            "S aa",
            "S synonymous",
            "other-CDS aa",
            "other-CDS synonymous",
            "noncoding",
        ]
        b3 = pd.DataFrame(index=branch_types, columns=b3_cats, data=0)
        for bt in branch_types:
            s_bt = spike_rows[spike_rows["branch_type"] == bt]
            o_bt = other[other["branch_type"] == bt]
            b3.loc[bt, "S aa"] = int((s_bt["_class"] == "aa").sum())
            b3.loc[bt, "S synonymous"] = int((s_bt["_class"] == "synonymous").sum())
            b3.loc[bt, "other-CDS aa"] = int((o_bt["_class"] == "aa").sum())
            b3.loc[bt, "other-CDS synonymous"] = int(
                (o_bt["_class"] == "synonymous").sum()
            )
            b3.loc[bt, "noncoding"] = int(noncoding.loc[bt])

    spike_aa_mutations = build_spike_aa_table(df, pos, neg)

    for pheno_display, scorer in scorers.items():
        col = []
        for _, row in spike_aa_mutations.iterrows():
            wt, site, mutant = parse_aa_mut(row["aa_mutation"])
            col.append(scorer.single_mut_effect(wt, site, mutant))
        spike_aa_mutations[pheno_display] = col

    # H2H: golden orange / medium gray; human: deep orange / dark gray.
    if pos == "H2H":
        pos_color, neg_color = "#E69F00", "#999999"
    else:
        pos_color, neg_color = "#D55E00", "#666666"

    all_expanded = {}
    mw_pvals = {}
    dist_records = []
    for pheno_display in scorers:
        pheno_expanded = {}
        pheno_rows = []
        for branch in [pos, neg]:  # the branch class is also the column of its counts
            sub = spike_aa_mutations[
                spike_aa_mutations[pheno_display].notna()
                & (spike_aa_mutations[branch] > 0)
            ]
            exp = (
                sub[pheno_display]
                .repeat(sub[branch].astype(int))
                .reset_index(drop=True)
            )
            pheno_expanded[branch] = exp
            all_expanded[(pheno_display, branch)] = exp
            pheno_rows.append(
                {
                    "phenotype": pheno_display,
                    "branch_type": branch,
                    "n_mutations": len(sub),
                    "n_occurrences": int(sub[branch].sum()),
                    "p25": exp.quantile(0.25),
                    "median": exp.quantile(0.50),
                    "p75": exp.quantile(0.75),
                }
            )
        exp_pos, exp_neg = pheno_expanded[pos], pheno_expanded[neg]
        if len(exp_pos) > 0 and len(exp_neg) > 0:
            _, mw_p = scipy_stats.mannwhitneyu(
                exp_pos, exp_neg, alternative="two-sided"
            )
        else:
            mw_p = float("nan")
        for row in pheno_rows:
            row["MW_p"] = mw_p
        mw_pvals[pheno_display] = mw_p
        dist_records.extend(pheno_rows)
    dist_df = pd.DataFrame(dist_records)

    plot_effect_pyramids(
        all_expanded,
        list(scorers.keys()),
        pos,
        neg,
        pos_color,
        neg_color,
        mw_pvals,
        out.effect_dist_plot,
    )

    # ---- Compose report ----
    sections = []
    sections.append(f"=== {pos} Mutation Analysis Report ===\n")
    sections.append(
        f"Total mutation rows: {len(df)}  "
        f"({pos}: {(df['branch_type'] == pos).sum()}, "
        f"{neg}: {(df['branch_type'] == neg).sum()})\n"
        "Counts are per-(branch, mutation) row — a recurrent mutation occurring on\n"
        "two branches contributes 2. A mutation in two overlapping CDSs counts once:\n"
        "as amino-acid changing if it changes the protein in either CDS, attributed\n"
        "to the first CDS in which it does so, and otherwise as synonymous.\n"
    )

    b1_heading = "--- Breakdown 1: by mutation effect ---\n"
    if spike_only:
        b1_heading += (
            "Spike (S) is the only annotated CDS, so all aa and synonymous "
            "mutations below are in spike.\n"
        )
    sections.append(b1_heading)
    rows1 = [
        (k, str(int(b1.loc[pos, k])), str(int(b1.loc[neg, k]))) for k in class_keys
    ]
    rows1.append(("total", str(int(b1.loc[pos].sum())), str(int(b1.loc[neg].sum()))))
    sections.append(fmt_table(("class", pos, neg), rows1))
    sections.append("")

    # Breakdown 1 stats: single Fisher 2x2 on aa vs syn, pos vs neg.
    b1_aa_h, b1_syn_h = int(b1.loc[pos, "aa"]), int(b1.loc[pos, "synonymous"])
    b1_aa_n, b1_syn_n = (
        int(b1.loc[neg, "aa"]),
        int(b1.loc[neg, "synonymous"]),
    )
    r_h, r_n, b1_or, b1_lo, b1_hi, b1_p = fisher_2x2(
        b1_aa_h, b1_syn_h, b1_aa_n, b1_syn_n
    )
    b1_stats = (
        f"aa:syn ratios — {pos}: {_fmt_ratio(r_h)},  {neg}: {_fmt_ratio(r_n)}\n"
        f"odds ratio ({pos} aa vs. {neg} aa | coding): "
        f"{_fmt_or(b1_or)} (95% CI {_fmt_ci(b1_lo, b1_hi)})\n"
        f"Fisher exact p = {_fmt_p(b1_p)}"
    )
    sections.append(b1_stats)
    sections.append("")
    print("Breakdown 1: " + b1_stats.replace("\n", " | "))

    # numbers for the figure (read by plot_tree_figure.py)
    summary_stats = {"pos": pos, "neg": neg, "spike_only": spike_only, "groups": {}}
    # spike mutation effects, in the order of the config; each value is one occurrence of a
    # mutation (a mutation on k branches contributes k values), as in the effect plot
    summary_stats["effects"] = [
        {
            "phenotype": pheno,
            "pos_values": sorted(float(v) for v in all_expanded[(pheno, pos)]),
            "neg_values": sorted(float(v) for v in all_expanded[(pheno, neg)]),
            "mw_p": float(mw_pvals[pheno]),
        }
        for pheno in scorers
    ]
    if spike_only:
        # every coding mutation is in spike
        summary_stats["groups"][SPIKE_CDS] = group_stats(
            b1_aa_h, b1_syn_h, b1_aa_n, b1_syn_n
        )

    if not spike_only:
        sections.append("--- Breakdown 2: per-CDS ---\n")
        rows2 = []
        per_cds_counts = []
        for c in cds_list:
            pos_aa = (
                int(b2.loc[(c, pos), "aa"])
                if (c, pos) in b2.index and "aa" in b2.columns
                else 0
            )
            pos_syn = (
                int(b2.loc[(c, pos), "synonymous"])
                if (c, pos) in b2.index and "synonymous" in b2.columns
                else 0
            )
            neg_aa = (
                int(b2.loc[(c, neg), "aa"])
                if (c, neg) in b2.index and "aa" in b2.columns
                else 0
            )
            neg_syn = (
                int(b2.loc[(c, neg), "synonymous"])
                if (c, neg) in b2.index and "synonymous" in b2.columns
                else 0
            )
            rows2.append((c, str(pos_aa), str(pos_syn), str(neg_aa), str(neg_syn)))
            per_cds_counts.append((c, pos_aa, pos_syn, neg_aa, neg_syn))
        sections.append(
            fmt_table(
                ("CDS", f"{pos} aa", f"{pos} syn", f"{neg} aa", f"{neg} syn"),
                rows2,
            )
        )
        sections.append("")
        sections.append(
            f"noncoding rows — {pos}: {int(noncoding.loc[pos])}, "
            f"{neg}: {int(noncoding.loc[neg])}\n"
        )

        # Breakdown 2 stats: per-CDS Fisher 2x2 with BH FDR across tested CDSs.
        tested = [t for t in per_cds_counts if (t[1] + t[2] + t[3] + t[4]) > 0]
        skipped = [t[0] for t in per_cds_counts if (t[1] + t[2] + t[3] + t[4]) == 0]
        per_cds_results = []
        for c, h_aa, h_syn, n_aa, n_syn in tested:
            rh, rn, or_, lo, hi, p = fisher_2x2(h_aa, h_syn, n_aa, n_syn)
            per_cds_results.append((c, rh, rn, or_, lo, hi, p))
        qvals = bh_adjust([r[6] for r in per_cds_results])
        b2_rows = [
            (
                c,
                _fmt_ratio(rh),
                _fmt_ratio(rn),
                _fmt_or(or_),
                _fmt_ci(lo, hi),
                _fmt_p(p),
                _fmt_p(q),
            )
            for (c, rh, rn, or_, lo, hi, p), q in zip(per_cds_results, qvals)
        ]
        sections.append(
            fmt_table(
                (
                    "CDS",
                    f"{pos} aa:syn",
                    f"{neg} aa:syn",
                    "OR",
                    "OR 95% CI",
                    "p",
                    "q (BH)",
                ),
                b2_rows,
            )
        )
        sections.append("")
        if skipped:
            sections.append(
                f"Skipped (no coding mutations in either branch_type): {', '.join(skipped)}\n"
            )
        for row in b2_rows:
            print("Breakdown 2: " + " | ".join(row))

        sections.append("--- Breakdown 3: Spike vs. other CDSs ---\n")
        rows3 = [
            (cat, str(int(b3.loc[pos, cat])), str(int(b3.loc[neg, cat])))
            for cat in b3.columns
        ]
        sections.append(fmt_table(("class", pos, neg), rows3))
        sections.append("")

        # Breakdown 3a: S-only and other-only Fisher tests.
        s_h_aa = int(b3.loc[pos, "S aa"])
        s_h_syn = int(b3.loc[pos, "S synonymous"])
        s_n_aa = int(b3.loc[neg, "S aa"])
        s_n_syn = int(b3.loc[neg, "S synonymous"])
        o_h_aa = int(b3.loc[pos, "other-CDS aa"])
        o_h_syn = int(b3.loc[pos, "other-CDS synonymous"])
        o_n_aa = int(b3.loc[neg, "other-CDS aa"])
        o_n_syn = int(b3.loc[neg, "other-CDS synonymous"])
        s_rh, s_rn, s_or, s_lo, s_hi, s_p = fisher_2x2(s_h_aa, s_h_syn, s_n_aa, s_n_syn)
        o_rh, o_rn, o_or, o_lo, o_hi, o_p = fisher_2x2(o_h_aa, o_h_syn, o_n_aa, o_n_syn)
        b3_lines = [
            f"S:           aa:syn  {pos} {_fmt_ratio(s_rh)},  {neg} {_fmt_ratio(s_rn)};"
            f"  OR {_fmt_or(s_or)} (95% CI {_fmt_ci(s_lo, s_hi)}), p = {_fmt_p(s_p)}",
            f"other-CDS:   aa:syn  {pos} {_fmt_ratio(o_rh)},  {neg} {_fmt_ratio(o_rn)};"
            f"  OR {_fmt_or(o_or)} (95% CI {_fmt_ci(o_lo, o_hi)}), p = {_fmt_p(o_p)}",
        ]
        for line in b3_lines:
            print("Breakdown 3a: " + line)
        summary_stats["groups"][SPIKE_CDS] = group_stats(
            s_h_aa, s_h_syn, s_n_aa, s_n_syn
        )
        summary_stats["groups"]["other"] = group_stats(o_h_aa, o_h_syn, o_n_aa, o_n_syn)

        # Breakdown 3b: interaction test (logistic LRT, Woolf fallback).
        coding = df[df["_class"].isin(["aa", "synonymous"])]
        inter = interaction_test(coding, pos, neg)
        # the one-sided P assumes `ror` is (S odds ratio) / (other-CDS odds ratio); check
        # that against the odds ratios of the two tables so the direction cannot flip
        if (inter["ror"] > 1) != (s_or > o_or):
            raise ValueError(
                f"Interaction ratio of odds ratios {inter['ror']:.3g} is inconsistent "
                f"with the S odds ratio {s_or:.3g} and other-CDS odds ratio {o_or:.3g}"
            )
        summary_stats["interaction"] = {
            "ror": inter["ror"],
            "ror_low": inter["ror_low"],
            "ror_high": inter["ror_high"],
            "p_two_sided": inter["p"],
            "p_greater": inter["p_greater"],
            "method": inter["method"],
        }
        method_label = (
            "logistic regression LRT"
            if inter["method"] == "logistic_LRT"
            else "Woolf homogeneity test"
        )
        b3b_lines = [
            f"Interaction (S vs. other × {pos} vs. {neg}), {method_label}:",
            f"  ratio of odds ratios = {_fmt_or(inter['ror'])}"
            f" (95% CI {_fmt_ci(inter['ror_low'], inter['ror_high'])}),"
            f" two-sided p = {_fmt_p(inter['p'])},"
            f" one-sided p (S > other) = {_fmt_p(inter['p_greater'])}",
        ]
        print(f"Breakdown 3b ({inter['method']}): " + " ".join(b3b_lines))

        sections.append("\n".join(b3_lines + b3b_lines))
        sections.append("")

    sections.append(
        "--- Spike mutation effect distribution (occurrence-weighted) ---\n"
    )
    sections.append(
        f"For each phenotype, the table below shows the distribution of measured spike\n"
        f"mutation effects separately for {pos} and {neg} branches. Effects are weighted\n"
        f"by occurrence count: a mutation appearing on two branches contributes two values\n"
        f"to the distribution. Mutations with no measured effect for a given phenotype are\n"
        f"excluded from that phenotype's rows. The Mann-Whitney p-value tests whether the\n"
        f"two branch types tend to accumulate mutations with different phenotypic effects\n"
        f"(two-sided Wilcoxon rank-sum test on the occurrence-weighted effect values);\n"
        f"note that the same mutation can appear in both groups, so the p-value is\n"
        f"approximate.\n"
    )
    dist_rows = [
        (
            r["phenotype"],
            r["branch_type"],
            str(r["n_mutations"]),
            str(r["n_occurrences"]),
            f"{r['p25']:.3f}",
            f"{r['median']:.3f}",
            f"{r['p75']:.3f}",
            _fmt_p(r["MW_p"]),
        )
        for _, r in dist_df.iterrows()
    ]
    sections.append(
        fmt_table(
            (
                "phenotype",
                "branch_type",
                "n mutations",
                "n occurrences",
                "p25",
                "median",
                "p75",
                "Mann-Whitney p",
            ),
            dist_rows,
        )
    )
    sections.append("")

    sections.append("--- Spike amino-acid mutations ---\n")
    if spike_aa_mutations.empty:
        sections.append("(no spike aa mutations)\n")
    else:
        pheno_cols = list(scorers.keys())
        headers4 = ("S aa mutation", pos, neg, "total") + tuple(pheno_cols)
        rows4 = []
        for _, r in spike_aa_mutations.iterrows():
            row = (
                str(r["aa_mutation"]),
                str(int(r[pos])),
                str(int(r[neg])),
                str(int(r["total"])),
            )
            for pheno in pheno_cols:
                # a mutation with no measured effect for this phenotype is nan
                row += (f"{r[pheno]:.3f}",)
            rows4.append(row)
        sections.append(fmt_table(headers4, rows4))

    report = "\n".join(sections) + "\n"
    with open(out.report, "w") as f:
        f.write(report)
    print(f"Wrote report to {out.report}")

    with open(out.stats, "w") as f:
        json.dump(summary_stats, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"Wrote summary statistics to {out.stats}")
    print()
    print("=== Spike amino-acid mutation table ===")
    print(spike_aa_mutations.to_string(index=False))


main()
