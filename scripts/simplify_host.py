"""Simplify host names in metadata and apply curated host overrides.

Maps "Homo sapiens" -> "human" and "Camelus*" -> "camel", raising an error if any
host value cannot be mapped. Then applies curated overrides (optional TSV with
columns ``accession``, ``host``, ``notes``; accessions are matched ignoring version
suffixes such as ``.1``) for accessions whose NCBI record lacks a host or has a
wrong one. Finally requires every host to be "human" or "camel", raising an error
listing the offending accessions otherwise.
Called by Snakemake rule ``simplify_host``.
"""

import sys

import pandas as pd

ALLOWED_HOSTS = {"human", "camel"}

# ---------------------------------------------------------------------------
# Snakemake interface
# ---------------------------------------------------------------------------
metadata_path = snakemake.input.metadata
out_metadata_path = snakemake.output.metadata
log_path = snakemake.log[0]

# empty list when the ``host_overrides`` config value is null
host_overrides_paths = snakemake.input.host_overrides
if isinstance(host_overrides_paths, str):
    host_overrides_paths = [host_overrides_paths]
host_overrides_paths = list(host_overrides_paths)
if len(host_overrides_paths) > 1:
    raise ValueError(f"Expected at most one host overrides TSV: {host_overrides_paths}")

sys.stdout = sys.stderr = open(log_path, "w")

# ---------------------------------------------------------------------------
# Read and simplify
# ---------------------------------------------------------------------------
print("Reading metadata...")
meta = pd.read_csv(metadata_path, sep="\t", dtype=str)
print(f"  Rows: {len(meta)}")


def simplify_host(h):
    if pd.isna(h):
        return h
    if h == "Homo sapiens":
        return "human"
    if h.startswith("Camelus"):
        return "camel"
    raise ValueError(f"Unexpected host value: {h!r}")


meta["host"] = meta["host"].map(simplify_host)
print(
    f"  Host counts after simplification:\n{meta['host'].value_counts(dropna=False).to_string()}"
)

# ---------------------------------------------------------------------------
# Apply curated host overrides
# ---------------------------------------------------------------------------
if host_overrides_paths:
    overrides_path = host_overrides_paths[0]
    print(f"\nApplying host overrides from {overrides_path}...")
    overrides = pd.read_csv(overrides_path, sep="\t", dtype=str)
    for col in ["accession", "host"]:
        if col not in overrides.columns:
            raise ValueError(f"Host overrides TSV {overrides_path!r} missing {col!r}")
    if overrides[["accession", "host"]].isna().any().any():
        raise ValueError(
            f"Host overrides TSV {overrides_path!r} has empty accession or host values"
        )
    bad_hosts = sorted(set(overrides["host"]) - ALLOWED_HOSTS)
    if bad_hosts:
        raise ValueError(
            f"Host overrides TSV {overrides_path!r} has hosts other than "
            f"{sorted(ALLOWED_HOSTS)}: {bad_hosts}"
        )

    overrides["_accession_bare"] = overrides["accession"].str.replace(
        r"\.\d+$", "", regex=True
    )
    duplicated = overrides.loc[
        overrides["_accession_bare"].duplicated(keep=False), "accession"
    ].tolist()
    if duplicated:
        raise ValueError(
            f"Duplicate accessions in host overrides TSV {overrides_path!r}: {duplicated}"
        )

    meta["_accession_bare"] = meta["accession"].str.replace(r"\.\d+$", "", regex=True)
    for _, row in overrides.iterrows():
        is_match = meta["_accession_bare"] == row["_accession_bare"]
        if not is_match.any():
            print(f"  {row['accession']}: not in this metadata, skipped")
            continue
        for i in meta.index[is_match]:
            print(
                f"  {meta.at[i, 'accession']}: host {meta.at[i, 'host']!r} "
                f"-> {row['host']!r}"
            )
            meta.at[i, "host"] = row["host"]
    meta = meta.drop(columns="_accession_bare")
else:
    print("\nNo host overrides configured.")

# ---------------------------------------------------------------------------
# Require every host to be human or camel
# ---------------------------------------------------------------------------
unexpected = meta.loc[~meta["host"].isin(ALLOWED_HOSTS), ["accession", "host"]]
if len(unexpected):
    raise ValueError(
        f"{len(unexpected)} accession(s) have a host that is not one of "
        f"{sorted(ALLOWED_HOSTS)} (after applying any overrides): "
        f"{unexpected.to_dict('records')}. Add a row for each to the host overrides "
        f"TSV (config key 'host_overrides') with host 'human' or 'camel'."
    )
print(f"\nFinal host counts:\n{meta['host'].value_counts(dropna=False).to_string()}")

# ---------------------------------------------------------------------------
# Write output
# ---------------------------------------------------------------------------
meta.to_csv(out_metadata_path, sep="\t", index=False)
print("Done.")
