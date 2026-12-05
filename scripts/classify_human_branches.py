"""Classify human branches on a phylogenetic tree.

A branch is *human* if it leads to a human tip or to an internal node whose
entire descendant clade is monophyletic for ``host == "human"`` (every tip in
the subtree is human). All other branches are *non-human*. See ``README.md``
for the conceptual overview.

The script is invoked from the ``classify_human_branches`` rule in the
``Snakefile`` and reads its inputs/outputs/log from the ``snakemake`` object
injected by Snakemake.

This script is intentionally self-contained — the loader, regex, and writer
helpers parallel ``classify_h2h_branches.py`` rather than being imported from a
shared module.
"""

import collections
import json
import re
import sys

import pandas as pd
from Bio import Phylo

# ---------------------------------------------------------------------------
# Setup: redirect stdout/stderr to the log first so any traceback is captured.
# ---------------------------------------------------------------------------
sys.stderr = sys.stdout = open(snakemake.log[0], "w")


NT_MUT_RE = re.compile(r"^([ACGT])(\d+)([ACGT])$")
AA_MUT_RE = re.compile(r"^([A-Z\*])(\d+)([A-Z\*])$")

# Auspice "Branch Labels" dropdown entry name. Only branches with at least one
# nt mutation get a label; zero-divergence branches are omitted from the JSON.
HUMAN_LABEL_KEY = "Human class for mutated branches"


def load_tree(tree_path):
    """Return (children map, tips set, internals set, root name)."""
    tree = Phylo.read(tree_path, "newick")
    children = {}
    tips = set()
    internals = set()
    seen = set()

    for clade in tree.find_clades():
        name = clade.name
        if not name:
            raise ValueError(f"Encountered tree node without a name: {clade!r}")
        if name in seen:
            raise ValueError(f"Duplicate node name in tree: {name!r}")
        seen.add(name)
        children[name] = [c.name for c in clade.clades]
        if clade.clades:
            internals.add(name)
        else:
            tips.add(name)

    root_name = tree.root.name

    print(f"Loaded tree from {tree_path}: {len(tips)} tips, {len(internals)} internals")
    print(f"Root node: {root_name}")
    return children, tips, internals, root_name


def load_nt_muts(nt_muts_path, all_nodes, root_name):
    """Return (muts-by-node map, divergence-by-node map)."""
    with open(nt_muts_path) as f:
        nt = json.load(f)

    nodes = nt["nodes"]
    missing = all_nodes - set(nodes)
    if missing:
        raise ValueError(
            f"{len(missing)} tree node(s) absent from nt_muts.json (e.g. "
            f"{sorted(missing)[:5]})"
        )

    muts_by_node = {n: list(nodes[n].get("muts", [])) for n in all_nodes}
    # `augur ancestral` records mutations from the JSON's `reference.nuc` to the
    # root node on the root node itself; these do not represent a real branch
    # (the root has no incoming branch) and are ignored here.
    if muts_by_node[root_name]:
        print(
            f"Root node {root_name!r} carries {len(muts_by_node[root_name])} nt "
            "mutation(s) from the augur reference; these are ignored (no incoming "
            "branch)."
        )
        muts_by_node[root_name] = []
    divergence = {n: len(muts_by_node[n]) for n in all_nodes}
    print(
        f"Loaded nt mutations: {sum(divergence.values())} total mutations across "
        f"{sum(1 for v in divergence.values() if v > 0)} divergent branches"
    )
    return muts_by_node, divergence


def load_metadata(metadata_path, tips):
    df = pd.read_csv(metadata_path, sep="\t", dtype=str)
    # dates play no part in the human/non-human classification, which uses only hosts
    for col in ("accession", "host"):
        if col not in df.columns:
            raise ValueError(f"metadata is missing required column {col!r}")
    if df["accession"].duplicated().any():
        dupes = df.loc[df["accession"].duplicated(), "accession"].tolist()
        raise ValueError(f"metadata has duplicate accession values: {dupes[:5]}")

    metadata_acc = set(df["accession"])
    only_in_tree = tips - metadata_acc
    only_in_metadata = metadata_acc - tips
    if only_in_tree or only_in_metadata:
        raise ValueError(
            "Tree tips and metadata accessions must match exactly. "
            f"In tree but not metadata: {sorted(only_in_tree)[:5]} "
            f"(n={len(only_in_tree)}). "
            f"In metadata but not tree: {sorted(only_in_metadata)[:5]} "
            f"(n={len(only_in_metadata)})."
        )

    host_of = dict(zip(df["accession"], df["host"]))
    counts = collections.Counter(host_of[t] for t in tips)
    print(f"Host annotation counts among tips: {dict(counts)}")
    return host_of


def classify_human_branches(tips, internals, children, host_of, root_name):
    """Return a set of child-node names whose incoming branch is *human*.

    The branch into ``n`` is human iff every tip in ``n``'s subtree has
    ``host == "human"``. Computed by post-order traversal: tips memoize their
    own host status, internals AND their children's flags. A node's own
    incoming branch is then included iff its flag is True (and it is not the
    root, which has no incoming branch).
    """
    all_human = {}

    # Iterative post-order via explicit stack so we don't blow the recursion
    # limit on deep trees. Two-pass per node: first time we push children,
    # second time we aggregate.
    stack = [(root_name, False)]
    while stack:
        node, ready = stack.pop()
        if not ready:
            stack.append((node, True))
            for c in children[node]:
                stack.append((c, False))
            continue
        if node in tips:
            all_human[node] = host_of[node] == "human"
        else:
            kids = children[node]
            assert kids, f"internal node {node!r} has no children"
            all_human[node] = all(all_human[c] for c in kids)

    human_branches = {n for n in (tips | internals) if n != root_name and all_human[n]}

    n_human_tip_branches = sum(1 for t in tips if t != root_name and all_human[t])
    n_human_internal_branches = sum(
        1 for n in internals if n != root_name and all_human[n]
    )
    print(
        f"Human branches: {len(human_branches)} total "
        f"({n_human_tip_branches} tip branches, "
        f"{n_human_internal_branches} internal branches)"
    )
    n_total_branches = len(tips | internals) - 1  # exclude root
    print(
        f"Non-human branches: {n_total_branches - len(human_branches)} "
        f"(of {n_total_branches} total branches)"
    )
    return human_branches


def write_human_branches_json(path, all_nodes, root_name, human_branches, divergence):
    """Emit augur per-branch labels JSON.

    Per augur's node-data format, branch labels live under the top-level
    "branches" key; see ``augur.export_v2.create_branch_labels``. Only
    branches with at least one nt mutation (divergence > 0) are labeled;
    zero-divergence branches are omitted so the Auspice label only appears
    where there are mutations to compare.
    """
    branches_out = {}
    skipped_zero_div = 0
    for n in all_nodes:
        if n == root_name:
            continue
        if divergence[n] == 0:
            skipped_zero_div += 1
            continue
        branches_out[n] = {
            "labels": {HUMAN_LABEL_KEY: "human" if n in human_branches else "non-human"}
        }
    with open(path, "w") as f:
        json.dump({"branches": branches_out}, f, indent=2, sort_keys=True)
    print(
        f"Wrote {path}: {len(branches_out)} labeled branches "
        f"({skipped_zero_div} zero-divergence branches omitted)"
    )


def build_cds_table(aa_muts):
    """Return ordered list of (name, start, end, strand) CDS records."""
    annotations = aa_muts["annotations"]
    cds_records = []
    for name, info in annotations.items():
        if name == "nuc":
            continue
        if name == "noncoding":
            raise ValueError(
                "An annotated CDS is literally named 'noncoding', which collides "
                "with the sentinel value used for non-coding mutations."
            )
        strand = info.get("strand")
        if strand != "+":
            raise ValueError(
                f"CDS {name!r} has strand {strand!r}; only '+' strand is supported. "
                "TODO: implement '-' strand codon arithmetic if needed."
            )
        cds_records.append((name, int(info["start"]), int(info["end"]), strand))
    print(f"Loaded {len(cds_records)} CDS annotations: {[r[0] for r in cds_records]}")
    return cds_records


def write_mutation_tsv(
    path,
    all_nodes,
    root_name,
    nt_muts_by_node,
    aa_muts_by_node,
    cds_records,
    human_branches,
):
    rows = []
    for n in sorted(all_nodes):
        if n == root_name:
            continue
        node_aa = aa_muts_by_node.get(n, {})
        for m in nt_muts_by_node[n]:
            match = NT_MUT_RE.match(m)
            if not match:
                raise ValueError(
                    f"nt mutation {m!r} on branch {n!r} does not match expected "
                    "[ACGT]<pos>[ACGT] pattern"
                )
            pos = int(match.group(2))
            hits = [c for c in cds_records if c[1] <= pos <= c[2]]

            if not hits:
                cds_str = "noncoding"
                aa_str = "noncoding"
            else:
                cds_names = []
                aa_results = []
                for cds_name, cds_start, _cds_end, _strand in hits:
                    aa_pos = ((pos - cds_start) // 3) + 1
                    aa_match = None
                    for aa_mut in node_aa.get(cds_name, []):
                        am = AA_MUT_RE.match(aa_mut)
                        if am is None:
                            raise ValueError(
                                f"aa mutation {aa_mut!r} on branch {n!r} CDS "
                                f"{cds_name!r} does not match expected pattern"
                            )
                        if int(am.group(2)) == aa_pos:
                            aa_match = aa_mut
                            break
                    cds_names.append(cds_name)
                    aa_results.append(
                        f"{cds_name}:{aa_match}" if aa_match else "synonymous"
                    )
                cds_str = ",".join(cds_names)
                aa_str = ",".join(aa_results)

            rows.append(
                {
                    "branch": n,
                    "branch_type": "human" if n in human_branches else "non-human",
                    "nt_mutation": m,
                    "nt_position": pos,
                    "aa_mutation": aa_str,
                    "CDS": cds_str,
                }
            )

    df = pd.DataFrame(
        rows,
        columns=[
            "branch",
            "branch_type",
            "nt_mutation",
            "nt_position",
            "aa_mutation",
            "CDS",
        ],
    )
    df = df.sort_values(["branch", "nt_position"], kind="stable")
    df = df.drop(columns=["nt_position"])
    df.to_csv(path, sep="\t", index=False)
    print(f"Wrote {path}: {len(df)} mutation rows")
    return df


def main():
    inp = snakemake.input
    out = snakemake.output

    children, tips, internals, root_name = load_tree(inp.tree)
    all_nodes = tips | internals

    nt_muts_by_node, divergence = load_nt_muts(inp.nt_muts, all_nodes, root_name)

    host_of = load_metadata(inp.metadata, tips)
    human_tips = {t for t in tips if host_of[t] == "human"}
    print(f"Human tips: {len(human_tips)} / {len(tips)}")

    human_branches = classify_human_branches(
        tips, internals, children, host_of, root_name
    )

    write_human_branches_json(
        out.human_branches, all_nodes, root_name, human_branches, divergence
    )

    with open(inp.aa_muts) as f:
        aa_muts = json.load(f)
    cds_records = build_cds_table(aa_muts)
    aa_nodes = aa_muts["nodes"]
    missing_aa = (all_nodes - {root_name}) - set(aa_nodes)
    if missing_aa:
        raise ValueError(
            f"{len(missing_aa)} non-root tree node(s) absent from aa_muts.json "
            f"(e.g. {sorted(missing_aa)[:5]})"
        )
    aa_muts_by_node = {n: aa_nodes[n].get("aa_muts", {}) for n in aa_nodes}

    df = write_mutation_tsv(
        out.human_mutation_list,
        all_nodes,
        root_name,
        nt_muts_by_node,
        aa_muts_by_node,
        cds_records,
        human_branches,
    )

    # Final summary stats.
    total_branches = len(all_nodes) - 1
    total_muts = len(df)
    human_mask = df["branch_type"] == "human"
    coding_mask = df["CDS"] != "noncoding"
    aa_change_mask = df["aa_mutation"].str.contains(":", regex=False, na=False)

    print()
    print("=== Summary ===")
    print(f"Total branches: {total_branches}")
    print(f"Human branches: {len(human_branches)}")
    print(f"Total nt mutations across all branches: {total_muts}")
    print(f"  on human branches: {int(human_mask.sum())}")
    print(f"  in a CDS: {int(coding_mask.sum())}")
    print(f"  causing an aa change: {int(aa_change_mask.sum())}")
    print(f"  in a CDS, on human branches: {int((coding_mask & human_mask).sum())}")
    print(
        "  causing aa change, on human branches: "
        f"{int((aa_change_mask & human_mask).sum())}"
    )


main()
