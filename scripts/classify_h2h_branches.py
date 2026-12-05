"""Classify human-to-human (H2H) branches on a phylogenetic tree.

See ``README.md`` for the conceptual overview of the classification. The dates
compared against ``max_time_interval_days`` are the ``numdate`` values inferred by
``augur refine`` (read from ``branch_lengths.json``), which equal the collection date
for tips with a full date and are inferred within the reported range for the tips
whose collection date gives only a year or a month.

The script is invoked from the ``classify_h2h_branches`` rule in the
``Snakefile`` and reads its inputs/outputs/params/log from the ``snakemake``
object injected by Snakemake.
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
# nt mutation get a label; branches inside identical-sequence clusters are
# omitted from the output JSON.
H2H_LABEL_KEY = "H2H class for mutated branches"


class DSU:
    """Disjoint-set / union-find with path compression and union by rank."""

    def __init__(self, items):
        self._parent = {x: x for x in items}
        self._rank = {x: 0 for x in items}

    def find(self, x):
        root = x
        while self._parent[root] != root:
            root = self._parent[root]
        # Path compression.
        while self._parent[x] != root:
            self._parent[x], x = root, self._parent[x]
        return root

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return
        if self._rank[ra] < self._rank[rb]:
            ra, rb = rb, ra
        self._parent[rb] = ra
        if self._rank[ra] == self._rank[rb]:
            self._rank[ra] += 1


def load_tree(tree_path):
    """Return (parent map, tips set, internals set, root name)."""
    tree = Phylo.read(tree_path, "newick")
    parent = {}
    tips = set()
    internals = set()

    for clade in tree.find_clades():
        name = clade.name
        if not name:
            raise ValueError(f"Encountered tree node without a name: {clade!r}")
        if name in parent:
            raise ValueError(f"Duplicate node name in tree: {name!r}")
        parent[name] = None  # filled in below for non-root nodes
        if clade.clades:
            internals.add(name)
        else:
            tips.add(name)

    # Identify root and fill parents.
    root = tree.root
    root_name = root.name

    def _walk(clade):
        for child in clade.clades:
            parent[child.name] = clade.name
            _walk(child)

    _walk(root)

    print(f"Loaded tree from {tree_path}: {len(tips)} tips, {len(internals)} internals")
    print(f"Root node: {root_name}")
    return parent, tips, internals, root_name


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


def build_clusters(all_nodes, parent, divergence, root_name):
    """Union-find over zero-divergence branches; return cluster_id map and members."""
    dsu = DSU(all_nodes)
    for node in all_nodes:
        if node == root_name:
            continue
        if divergence[node] == 0:
            dsu.union(node, parent[node])

    cluster_of = {n: dsu.find(n) for n in all_nodes}
    # Re-key cluster ids to small ints in deterministic order.
    seen = {}
    cluster_id = {}
    for n in sorted(all_nodes):
        root = cluster_of[n]
        if root not in seen:
            seen[root] = len(seen)
        cluster_id[n] = seen[root]

    members = collections.defaultdict(list)
    for n, cid in cluster_id.items():
        members[cid].append(n)

    sizes = collections.Counter(len(v) for v in members.values())
    print(f"Identical-sequence clusters: {len(members)} total")
    print("Cluster size histogram (size: count):")
    for size in sorted(sizes):
        print(f"  {size}: {sizes[size]}")
    return cluster_id, members


def load_dates(branch_lengths_path, all_nodes):
    with open(branch_lengths_path) as f:
        bl = json.load(f)
    nodes = bl["nodes"]
    missing = all_nodes - set(nodes)
    if missing:
        raise ValueError(
            f"{len(missing)} tree node(s) absent from branch_lengths.json (e.g. "
            f"{sorted(missing)[:5]})"
        )
    numdate = {}
    for n in all_nodes:
        if "numdate" not in nodes[n]:
            raise ValueError(f"branch_lengths.json node {n!r} has no numdate")
        numdate[n] = float(nodes[n]["numdate"])
    print(f"Loaded numdates for {len(numdate)} nodes")
    return numdate


def load_metadata(metadata_path, tips):
    df = pd.read_csv(metadata_path, sep="\t", dtype=str)
    # the dates used for the time window are the inferred `numdate` of
    # branch_lengths.json, not the metadata `date`, so only these columns are needed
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


def classify_branches(
    human_tips,
    tips,
    parent,
    cluster_id,
    cluster_members,
    host_of,
    numdate,
    root_name,
    max_year_interval,
    max_parent_clusters,
):
    """Return a set of child-node names whose incoming branch is H2H-classified."""
    # Precompute which clusters contain at least one tip; the walk skips
    # ancestor clusters that contain only internal nodes (inferred ancestral
    # states with no sampled descendants attached at that cluster).
    cluster_has_tip = {
        cid: any(m in tips for m in members) for cid, members in cluster_members.items()
    }
    n_with_tip = sum(1 for v in cluster_has_tip.values() if v)
    print(f"Clusters containing >=1 tip: {n_with_tip} / {len(cluster_has_tip)}")

    h2h_branches = set()
    qualified_tips = 0
    skipped_no_tip_ancestor = 0
    skipped_no_partner = 0

    for t in sorted(human_tips):
        # Walk up until we reach the first ancestor cluster that (a) differs
        # from T's cluster and (b) contains a tip; pass through up to
        # max_parent_clusters ancestor clusters before giving up.
        path = [t]
        cluster_t = cluster_id[t]
        cur = t
        cur_cluster = cluster_t
        p = None
        parent_clusters_seen = 0
        skipped_tipless_clusters = []
        budget_exhausted = False
        while True:
            par = parent[cur]
            if par is None:
                break
            par_cluster = cluster_id[par]
            if par_cluster != cur_cluster:
                parent_clusters_seen += 1
                if cluster_has_tip[par_cluster]:
                    p = par
                    break
                skipped_tipless_clusters.append(par_cluster)
                if parent_clusters_seen >= max_parent_clusters:
                    budget_exhausted = True
                    break
                cur_cluster = par_cluster
            path.append(par)
            cur = par

        if p is None:
            reason = (
                f"exhausted max_parent_clusters={max_parent_clusters} budget"
                if budget_exhausted
                else "reached tree root"
            )
            print(
                f"  tip {t}: no tip-bearing ancestor cluster found ({reason}, "
                f"skipped tip-less clusters {skipped_tipless_clusters}); skipping"
            )
            skipped_no_tip_ancestor += 1
            continue

        # Look for a co-clustered human partner within the date window.
        cp_members = cluster_members[cluster_id[p]]
        # C_P is a different cluster from T's and every node is in exactly one
        # cluster, so T itself is never a candidate partner
        assert t not in cp_members, t
        partner = None
        partner_delta_years = None  # compare in years, convert to days for the log
        for u in cp_members:
            if host_of.get(u) != "human":
                continue
            delta = abs(numdate[u] - numdate[t])
            if delta <= max_year_interval:
                if partner is None or delta < partner_delta_years:
                    partner = u
                    partner_delta_years = delta

        if partner is None:
            print(
                f"  tip {t}: parent cluster {cluster_id[p]} (size "
                f"{len(cp_members)}) has no human tip within window; skipping"
            )
            skipped_no_partner += 1
            continue

        # Mark every branch on the path from T up through the divergent edge
        # entering C_P from below. That edge is named by its child — the topmost
        # node of the cluster just below C_P — which is already the last entry
        # in `path`. We do NOT mark P itself: P is the topmost node of C_P, so
        # P's incoming branch is the boundary above C_P, whose parent cluster
        # is not C_P and may not contain a qualifying partner.
        for node in path:
            if node == root_name:
                continue
            h2h_branches.add(node)
        qualified_tips += 1
        print(
            f"  tip {t} (numdate {numdate[t]:.4f}): cluster {cluster_t} -> "
            f"P {p} (cluster {cluster_id[p]}, parent_clusters_seen="
            f"{parent_clusters_seen}, skipped tip-less "
            f"{skipped_tipless_clusters}); partner {partner} "
            f"(numdate {numdate[partner]:.4f}, delta "
            f"{partner_delta_years * 365.25:.1f} days); marked {len(path)} branches"
        )

    print(
        f"Classification done: {qualified_tips} human tips qualified, "
        f"{skipped_no_tip_ancestor} skipped (no tip-bearing ancestor cluster), "
        f"{skipped_no_partner} skipped (no partner in window)"
    )
    print(f"Total H2H branches: {len(h2h_branches)}")
    return h2h_branches


def write_h2h_branches_json(path, all_nodes, root_name, h2h_branches, divergence):
    # Emit only the augur per-branch labels form so that the H2H annotation
    # appears as a branch label in Auspice but is NOT exposed as a node
    # attribute / coloring. Per augur's node-data format, branch labels live
    # under the top-level "branches" key (not "nodes"); see
    # augur.export_v2.create_branch_labels.
    #
    # Only branches with at least one nt mutation (divergence > 0) are labeled;
    # zero-divergence branches inside identical-sequence clusters are omitted
    # so the Auspice label only appears where there are mutations to compare.
    branches_out = {}
    skipped_zero_div = 0
    for n in all_nodes:
        if n == root_name:
            continue
        if divergence[n] == 0:
            skipped_zero_div += 1
            continue
        branches_out[n] = {
            "labels": {H2H_LABEL_KEY: "H2H" if n in h2h_branches else "not-H2H"}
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
    h2h_branches,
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
                    "branch_type": "H2H" if n in h2h_branches else "non-H2H",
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
    params = snakemake.params

    max_time_interval_days = float(params.max_time_interval_days)
    max_year_interval = max_time_interval_days / 365.25
    max_parent_clusters = int(params.max_parent_clusters)
    if max_parent_clusters < 1:
        raise ValueError(f"max_parent_clusters must be >= 1, got {max_parent_clusters}")
    print(
        f"max_time_interval_days = {max_time_interval_days} "
        f"({max_year_interval:.6f} years)"
    )
    print(f"max_parent_clusters = {max_parent_clusters}")

    parent, tips, internals, root_name = load_tree(inp.tree)
    all_nodes = tips | internals

    nt_muts_by_node, divergence = load_nt_muts(inp.nt_muts, all_nodes, root_name)

    cluster_id, cluster_members = build_clusters(
        all_nodes, parent, divergence, root_name
    )

    numdate = load_dates(inp.branch_lengths, all_nodes)
    host_of = load_metadata(inp.metadata, tips)

    human_tips = {t for t in tips if host_of[t] == "human"}
    print(f"Human tips: {len(human_tips)}")

    # Log clusters that contain >= 2 human tips (potential H2H sources).
    multi_human_clusters = [
        cid
        for cid, members in cluster_members.items()
        if sum(1 for m in members if m in human_tips) >= 2
    ]
    print(f"Clusters with >=2 human tips: {len(multi_human_clusters)}")

    h2h_branches = classify_branches(
        human_tips,
        tips,
        parent,
        cluster_id,
        cluster_members,
        host_of,
        numdate,
        root_name,
        max_year_interval,
        max_parent_clusters,
    )

    write_h2h_branches_json(
        out.h2h_branches, all_nodes, root_name, h2h_branches, divergence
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
        out.h2h_mutation_list,
        all_nodes,
        root_name,
        nt_muts_by_node,
        aa_muts_by_node,
        cds_records,
        h2h_branches,
    )

    # Final summary stats.
    total_branches = len(all_nodes) - 1
    total_muts = len(df)
    h2h_mask = df["branch_type"] == "H2H"
    coding_mask = df["CDS"] != "noncoding"
    # A row counts as an aa change if any per-CDS result is a real aa mutation;
    # those entries are formatted as "<CDS>:<MUT>", so the colon is the marker.
    aa_change_mask = df["aa_mutation"].str.contains(":", regex=False, na=False)

    print()
    print("=== Summary ===")
    print(f"Total branches: {total_branches}")
    print(f"H2H branches: {len(h2h_branches)}")
    print(f"Total nt mutations across all branches: {total_muts}")
    print(f"  on H2H branches: {int(h2h_mask.sum())}")
    print(f"  in a CDS: {int(coding_mask.sum())}")
    print(f"  causing an aa change: {int(aa_change_mask.sum())}")
    print(f"  in a CDS, on H2H branches: {int((coding_mask & h2h_mask).sum())}")
    print(
        "  causing aa change, on H2H branches: "
        f"{int((aa_change_mask & h2h_mask).sum())}"
    )


main()
