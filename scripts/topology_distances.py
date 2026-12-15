"""Quantify how much the topologies compared in the topology-sensitivity figure differ.

That figure asks whether the spike vs. non-spike mutation comparison depends on the
phylogeny the mutations are counted on. It is only meaningful if two things hold, and this
script establishes both:

1. Every tree counts mutations over an *identical* alignment, so topology is the only thing
   that differs between the panels. Checked here by comparing checksums; the script raises
   if the alignments are not identical.
2. The topologies genuinely differ from one another. If they were near-identical, the
   stability of the counts across them would say nothing at all. Quantified here as the
   number of bipartitions (splits) the trees share and the Robinson-Foulds distance.

Also reports, for each tree, how far `augur refine` moved the topology away from the tree
`augur tree` inferred, since refine resolves the polytomies left by IQ-TREE's `-czb`.

Writes one TSV with a row per comparison.
"""

import hashlib
import itertools

import pandas as pd

from Bio import Phylo


def file_md5(path):
    """Checksum of a file, read in chunks."""
    digest = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def tree_splits(path):
    """The non-trivial unrooted splits of a tree, and its set of tips.

    Each split is returned as whichever side does not contain a fixed reference tip, which
    makes the representation independent of where the tree happens to be rooted (`augur
    refine` reroots, so comparing rooted clades would report spurious differences).
    """
    tree = Phylo.read(path, "newick")
    tips = sorted(t.name for t in tree.get_terminals())
    if len(tips) != len(set(tips)):
        raise ValueError(f"{path} has duplicate tip names")
    if len(tips) < 4:
        raise ValueError(f"{path} has only {len(tips)} tips; nothing to compare")
    tipset = frozenset(tips)
    reference_tip = tips[0]
    splits = set()
    for clade in tree.get_nonterminals():
        side = frozenset(t.name for t in clade.get_terminals())
        if len(side) < 2 or len(side) > len(tipset) - 2:
            continue  # trivial: one side is a single tip or empty
        splits.add(side if reference_tip not in side else tipset - side)
    return splits, tipset


def compare_splits(name_a, name_b, comparison, splits_a, splits_b, n_tips):
    """One row of the output: how two sets of splits overlap."""
    shared = splits_a & splits_b
    union = splits_a | splits_b
    return {
        "comparison": comparison,
        "tree_a": name_a,
        "tree_b": name_b,
        "n_tips": n_tips,
        "max_possible_splits": n_tips - 3,
        "splits_a": len(splits_a),
        "splits_b": len(splits_b),
        "shared_splits": len(shared),
        "only_in_a": len(splits_a - splits_b),
        "only_in_b": len(splits_b - splits_a),
        "rf_distance": len(splits_a - splits_b) + len(splits_b - splits_a),
        "frac_shared": len(shared) / len(union) if union else float("nan"),
    }


tree_names = list(snakemake.params.tree_names)
refined_paths = list(snakemake.input.trees)
raw_paths = list(snakemake.input.raw_trees)
alignment_paths = list(snakemake.input.alignments)
out_tsv = snakemake.output.tsv

lengths = {len(tree_names), len(refined_paths), len(raw_paths), len(alignment_paths)}
if len(lengths) != 1:
    raise ValueError(
        "tree_names, trees, raw_trees and alignments must all be the same length, got "
        f"{len(tree_names)}, {len(refined_paths)}, {len(raw_paths)}, "
        f"{len(alignment_paths)}"
    )
if len(tree_names) < 2:
    raise ValueError(f"need at least two trees to compare, got {tree_names}")
if len(set(tree_names)) != len(tree_names):
    raise ValueError(f"duplicate tree names: {tree_names}")

# (1) the trees must count mutations over the same alignment, or any difference between
# them is not attributable to topology
digests = {
    name: file_md5(path) for name, path in zip(tree_names, alignment_paths)
}
if len(set(digests.values())) != 1:
    raise ValueError(
        "the trees do not count mutations over identical alignments, so differences "
        "between their mutation counts would not be due to topology alone; checksums of "
        f"{dict(zip(tree_names, alignment_paths))} are {digests}"
    )
print(f"All {len(tree_names)} trees count over the same alignment (md5 {digests[tree_names[0]]})")

# (2) how different are the topologies?
refined = {}
raw = {}
tipsets = {}
for name, refined_path, raw_path in zip(tree_names, refined_paths, raw_paths):
    refined[name], tipsets[name] = tree_splits(refined_path)
    raw[name], raw_tipset = tree_splits(raw_path)
    if raw_tipset != tipsets[name]:
        raise ValueError(
            f"{name}: the raw and refined trees have different tips "
            f"({len(raw_tipset)} vs. {len(tipsets[name])})"
        )

shared_tipset = tipsets[tree_names[0]]
for name, tipset in tipsets.items():
    if tipset != shared_tipset:
        raise ValueError(
            f"tree {name!r} has different tips from {tree_names[0]!r} "
            f"({len(tipset)} vs. {len(shared_tipset)}), so their topologies are not "
            "comparable"
        )
n_tips = len(shared_tipset)

rows = []
for name in tree_names:
    rows.append(
        compare_splits(name, name, "raw_vs_refined", raw[name], refined[name], n_tips)
    )
for name_a, name_b in itertools.combinations(tree_names, 2):
    rows.append(
        compare_splits(
            name_a, name_b, "refined_vs_refined", refined[name_a], refined[name_b], n_tips
        )
    )

df = pd.DataFrame(rows)
df.to_csv(out_tsv, sep="\t", index=False, float_format="%.4f")

print(f"\n{n_tips} tips, so at most {n_tips - 3} unrooted splits\n")
print(
    df.to_string(
        index=False,
        columns=[
            "comparison",
            "tree_a",
            "tree_b",
            "splits_a",
            "splits_b",
            "shared_splits",
            "rf_distance",
            "frac_shared",
        ],
    )
)
print(f"\nWrote {out_tsv}")
