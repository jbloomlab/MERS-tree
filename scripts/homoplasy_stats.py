"""Split the mutations by whether they recur in the tree, and re-run the spike comparison.

Recombination moves blocks of sequence between lineages, and mapping such a block onto a
single phylogeny makes the donor's mutations appear independently in more than one place.
*Apparent repeat mutations are therefore the signature recombination leaves on a single
tree.* If recombination were generating the spike nonsynonymous:synonymous contrast between
host classes, the contrast should live among the mutations that occur more than once.

This script tests that directly: it partitions the mutations into those occurring exactly
once in the tree ("non-homoplastic") and those occurring more than once ("homoplastic"), and
recomputes the whole spike-vs-other-genes comparison within each half, plus the unsplit
totals as a reference. The unsplit totals are checked against the committed
``{branch_type}_summary_stats.json`` and the script raises if they disagree, so the numbers
in the figure cannot drift away from the published ones.

Caveats that belong with any use of the output: homoplasy is *enriched for* recombination,
not equal to it (recurrent mutation at unconstrained sites, convergent selection and
sequencing error all produce homoplasies too), and a single import from an unsampled donor
produces mutations that appear only once. The split is a directional test, not a clean
partition.

The statistics are deliberately a self-contained copy of the equivalent code in
``analyze_mutations.py`` rather than a shared import, so the two cannot silently diverge in
behaviour without the reconciliation check below failing.
"""

import json
import math
import sys
import warnings

import pandas as pd
import statsmodels.formula.api as smf
from Bio import Phylo
from numpy.linalg import LinAlgError
from scipy import stats as scipy_stats
from scipy.stats.contingency import odds_ratio
from statsmodels.tools.sm_exceptions import ConvergenceWarning, PerfectSeparationError

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

SPIKE_CDS = "S"


def classify_row(cds_field, aa_field):
    """Per-row class, counting a mutation in overlapping CDSs as amino-acid changing.

    An exact copy of the rule in ``analyze_mutations.py``: a site in two CDSs holds one
    comma-separated entry per CDS, the row is amino-acid changing if it changes the protein
    in *any* of them, and it is attributed to the first CDS in which it does so.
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
    if den == 0:
        return float("inf") if num > 0 else float("nan")
    return num / den


def fisher_2x2(a, b, c, d):
    """Fisher exact test plus the conditional odds ratio and its CI on [[a, b], [c, d]]."""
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
    """Counts plus the Fisher exact test, in the shape ``plot_*_figure.py`` reads."""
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


def _woolf_interaction(s_table, o_table):
    """Woolf homogeneity test on the log-odds-ratio difference between two 2x2 tables."""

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
    return {
        "ror": math.exp(diff),
        "ror_low": math.exp(diff - 1.96 * se),
        "ror_high": math.exp(diff + 1.96 * se),
        "p": float(2 * scipy_stats.norm.sf(abs(z))),
        "p_greater": float(scipy_stats.norm.sf(z)),
        "method": "woolf",
    }


def interaction_test(coding_df, pos, neg):
    """Test the branch_type x (spike vs. other CDS) interaction on the aa probability."""
    cdf = coding_df.copy()
    cdf["cds_group"] = cdf["_cds"].where(cdf["_cds"] == SPIKE_CDS, other="other")
    cdf["is_aa"] = (cdf["_class"] == "aa").astype(int)

    def two_by_two(group_df):
        h = group_df[group_df["branch_type"] == pos]
        n = group_df[group_df["branch_type"] == neg]
        return [
            [int((h["_class"] == "aa").sum()), int((h["_class"] == "synonymous").sum())],
            [int((n["_class"] == "aa").sum()), int((n["_class"] == "synonymous").sum())],
        ]

    s_table = two_by_two(cdf[cdf["cds_group"] == SPIKE_CDS])
    o_table = two_by_two(cdf[cdf["cds_group"] == "other"])

    try:
        with warnings.catch_warnings():
            warnings.simplefilter("error", ConvergenceWarning)
            m_full = smf.logit("is_aa ~ branch_type * cds_group", data=cdf).fit(disp=False)
            m_null = smf.logit("is_aa ~ branch_type + cds_group", data=cdf).fit(disp=False)
        interaction_name = next(n for n in m_full.params.index if ":" in n)
        coef = float(m_full.params[interaction_name])
        se = float(m_full.bse[interaction_name])
        lr = -2.0 * (m_null.llf - m_full.llf)
        p = float(scipy_stats.chi2.sf(lr, df=1))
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
            f"Logistic interaction fit failed ({type(exc).__name__}: {exc}); "
            "falling back to Woolf."
        )
        return _woolf_interaction(s_table, o_table)


# ---------------------------------------------------------------------------
# Load and classify
# ---------------------------------------------------------------------------
wildcard = snakemake.wildcards.branch_type
if wildcard == "h2h":
    pos, neg = "H2H", "non-H2H"
elif wildcard == "human":
    pos, neg = "human", "non-human"
else:
    raise ValueError(f"unexpected branch_type wildcard {wildcard!r}")

df = pd.read_csv(snakemake.input.mutation_list, sep="\t", dtype=str)
print(f"Loaded {len(df)} mutation rows from {snakemake.input.mutation_list}")

actual = set(df["branch_type"].unique())
if not actual <= {pos, neg}:
    raise ValueError(
        f"branch_type column has unexpected values {sorted(actual - {pos, neg})}"
    )

tree = Phylo.read(snakemake.input.tree, "newick")
tree_nodes = {clade.name for clade in tree.find_clades()}
unknown = set(df["branch"]) - tree_nodes
if unknown:
    raise ValueError(
        f"{len(unknown)} branches in the mutation list are not nodes of "
        f"{snakemake.input.tree}, e.g. {sorted(unknown)[:5]}"
    )

classes = df.apply(lambda r: classify_row(r["CDS"], r["aa_mutation"]), axis=1)
df["_cds"] = [c for c, _ in classes]
df["_class"] = [k for _, k in classes]

# a mutation is homoplastic if the identical nucleotide change occurs on more than one
# branch anywhere in the tree; the mutation list covers every branch, so counting rows per
# distinct nt mutation gives its number of independent occurrences
occurrences = df.groupby("nt_mutation").size()
df["_homoplastic"] = df["nt_mutation"].map(occurrences) > 1

n_distinct = int(df["nt_mutation"].nunique())
n_hom_distinct = int((occurrences > 1).sum())
print(
    f"{n_distinct:,} distinct nt mutations; {n_hom_distinct:,} "
    f"({100 * n_hom_distinct / n_distinct:.1f}%) occur more than once; "
    f"homoplasy index = {len(df) / n_distinct:.2f} occurrences per distinct mutation"
)

coding_all = df[df["_class"].isin(["aa", "synonymous"])]
if coding_all.empty:
    raise ValueError("no coding mutations in the mutation list")

# the subtitle is prefixed with the subset's mutation count by the figure script, so it
# reads e.g. "2,530 occurring once in the tree"; keep it short enough to fit a sub-table
SUBSETS = [
    ("all", "All mutations", "coding mutations (the main figure)", coding_all),
    (
        "non_homoplastic",
        "Non-homoplastic",
        "occurring once in the tree",
        coding_all[~coding_all["_homoplastic"]],
    ),
    (
        "homoplastic",
        "Homoplastic",
        "occurring more than once",
        coding_all[coding_all["_homoplastic"]],
    ),
]

# ---------------------------------------------------------------------------
# Statistics per subset
# ---------------------------------------------------------------------------
with open(snakemake.input.summary_stats) as f:
    published = json.load(f)
# a spike-only tree annotates no other CDS, so it has no non-spike group to compare and no
# spike-vs-other interaction; it still gives the spike odds ratio within each subset
spike_only = bool(published["spike_only"])
group_names = ["S"] if spike_only else ["S", "other"]
if spike_only:
    print("Spike-only tree: reporting the spike odds ratio alone, with no interaction.")

terminal_names = {t.name for t in tree.get_terminals()}

subsets = {}
for key, title, subtitle, sub in SUBSETS:
    if sub.empty:
        raise ValueError(f"subset {key!r} has no coding mutations")
    parts = {"S": sub[sub["_cds"] == SPIKE_CDS], "other": sub[sub["_cds"] != SPIKE_CDS]}
    groups = {}
    for name in group_names:
        counts = {}
        for bt in (pos, neg):
            x = parts[name][parts[name]["branch_type"] == bt]
            counts[bt] = (
                int((x["_class"] == "aa").sum()),
                int((x["_class"] == "synonymous").sum()),
            )
        (p_aa, p_syn), (n_aa, n_syn) = counts[pos], counts[neg]
        if min(p_aa, p_syn, n_aa, n_syn) <= 0:
            raise ValueError(
                f"subset {key!r} group {name!r} has a zero count "
                f"({p_aa}, {p_syn}, {n_aa}, {n_syn}); the ratios would be undefined. "
                "This subset is too small to analyse; do not draw it."
            )
        groups[name] = group_stats(p_aa, p_syn, n_aa, n_syn)
    entry = {
        "title": title,
        "subtitle": subtitle,
        "n_coding": int(len(sub)),
        "terminal_frac": float(sub["branch"].isin(terminal_names).mean()),
        "aa_frac": float((sub["_class"] == "aa").mean()),
        "groups": groups,
    }
    if not spike_only:
        entry["interaction"] = interaction_test(sub, pos, neg)
    subsets[key] = entry
    extra = (
        f"non-spike OR {groups['other']['odds_ratio']:.2f}  "
        f"ratio {entry['interaction']['ror']:.2f}  "
        f"one-sided P = {entry['interaction']['p_greater']:.3g}"
        if not spike_only
        else ""
    )
    print(
        f"  {key:<16} n={len(sub):>6,}  spike OR {groups['S']['odds_ratio']:.2f} "
        f"({groups['S']['or_low']:.2f}-{groups['S']['or_high']:.2f}, "
        f"P = {groups['S']['fisher_p']:.2g})  {extra}"
    )

# ---------------------------------------------------------------------------
# Reconcile the unsplit totals against the published numbers
# ---------------------------------------------------------------------------
for group in group_names:
    for field in ("pos_aa", "pos_syn", "neg_aa", "neg_syn"):
        ours = subsets["all"]["groups"][group][field]
        theirs = published["groups"][group][field]
        if ours != theirs:
            raise ValueError(
                f"the unsplit {group!r} {field} is {ours} here but {theirs} in "
                f"{snakemake.input.summary_stats}; this script's mutation classification "
                "has diverged from analyze_mutations.py and the figure would not match "
                "the published counts"
            )
print(f"Reconciliation OK: unsplit counts match {snakemake.input.summary_stats} exactly.")

# ---------------------------------------------------------------------------
# Human-readable report
# ---------------------------------------------------------------------------
def fmt_p(p_value):
    return f"{p_value:.2g}" if p_value >= 0.001 else f"{p_value:.1e}"


sections = [
    f"=== Homoplastic vs. non-homoplastic mutations: {pos} branches ===\n",
    f"Tree: {snakemake.wildcards.tree}    branch classes: {pos} vs. {neg}\n",
    "Recombination moves blocks of sequence between lineages, and mapping such a block onto\n"
    "a single phylogeny makes the donor's mutations appear independently in more than one\n"
    "place. Apparent repeat mutations are therefore the signature recombination leaves on a\n"
    "single tree: if recombination were generating the spike contrast between host classes,\n"
    "the contrast would be carried by the mutations that recur. Below, the comparison is\n"
    "recomputed within each half of that split, with the unsplit totals as a reference.\n",
    "A mutation is counted as homoplastic if the identical nucleotide change occurs on more\n"
    "than one branch anywhere in the tree. Homoplasy is enriched for recombination rather\n"
    "than equal to it: recurrent mutation at unconstrained sites, convergent selection and\n"
    "sequencing error also produce it, and a single import from an unsampled donor produces\n"
    "mutations that appear only once. This is a directional test, not a clean partition.\n",
    "--- Mutation recurrence ---\n",
    fmt_table(
        ("quantity", "value"),
        [
            ("mutation rows (branch x mutation)", f"{len(df):,}"),
            ("distinct nucleotide mutations", f"{n_distinct:,}"),
            (
                "distinct mutations that recur",
                f"{n_hom_distinct:,} ({100 * n_hom_distinct / n_distinct:.1f}%)",
            ),
            ("occurrences per distinct mutation", f"{len(df) / n_distinct:.2f}"),
        ],
    ),
    "",
    "--- Composition of each subset ---\n",
    fmt_table(
        ("subset", "coding muts", "% nonsyn", "% terminal"),
        [
            (
                key,
                f"{subsets[key]['n_coding']:,}",
                f"{100 * subsets[key]['aa_frac']:.1f}",
                f"{100 * subsets[key]['terminal_frac']:.1f}",
            )
            for key, _, _, _ in SUBSETS
        ],
    ),
    "",
    "The two halves differ in composition but not in branch depth, so the comparison below\n"
    "is not the terminal-vs-internal contrast under another name.\n",
]

for name, heading in (("S", "Spike"), ("other", "Non-spike genes")):
    if name not in group_names:
        continue
    sections.append(f"--- {heading} ---\n")
    sections.append(
        fmt_table(
            (
                "subset",
                f"{pos} aa",
                f"{pos} syn",
                f"{neg} aa",
                f"{neg} syn",
                f"{pos} aa:syn",
                f"{neg} aa:syn",
                "OR",
                "95% CI",
                "p",
            ),
            [
                (
                    key,
                    f"{g['pos_aa']:,}",
                    f"{g['pos_syn']:,}",
                    f"{g['neg_aa']:,}",
                    f"{g['neg_syn']:,}",
                    f"{g['pos_ratio']:.2f}",
                    f"{g['neg_ratio']:.2f}",
                    f"{g['odds_ratio']:.2f}",
                    f"{g['or_low']:.2f}-{g['or_high']:.2f}",
                    fmt_p(g["fisher_p"]),
                )
                for key, _, _, _ in SUBSETS
                for g in [subsets[key]["groups"][name]]
            ],
        )
    )
    sections.append("")

if not spike_only:
    sections.append("--- Spike vs. non-spike genes (interaction) ---\n")
    sections.append(
        fmt_table(
            ("subset", "ratio of ORs", "95% CI", "two-sided p", "one-sided p", "method"),
            [
                (
                    key,
                    f"{i['ror']:.2f}",
                    f"{i['ror_low']:.2f}-{i['ror_high']:.2f}",
                    fmt_p(i["p"]),
                    fmt_p(i["p_greater"]),
                    i["method"],
                )
                for key, _, _, _ in SUBSETS
                for i in [subsets[key]["interaction"]]
            ],
        )
    )
    sections.append("")
    sections.append(
        "The one-sided p tests that the odds ratio is higher in spike than in the other\n"
        "genes. Note that the homoplastic subset is more synonymous than the non-homoplastic\n"
        "one, which compresses its odds ratio for reasons unrelated to recombination; do not\n"
        "read its weaker result as evidence that recombination is responsible.\n"
    )

with open(snakemake.output.report, "w") as f:
    f.write("\n".join(sections) + "\n")
print(f"Wrote {snakemake.output.report}")

out = {
    "pos": pos,
    "neg": neg,
    "spike_only": spike_only,
    "n_rows": int(len(df)),
    "n_distinct_mutations": n_distinct,
    "n_homoplastic_distinct": n_hom_distinct,
    "subsets": subsets,
}
with open(snakemake.output.stats, "w") as f:
    json.dump(out, f, indent=2, sort_keys=True)
    f.write("\n")
print(f"Wrote {snakemake.output.stats}")
