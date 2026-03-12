"""Simplify host names in metadata.

Maps "Homo sapiens" -> "human" and "Camelus*" -> "camel".
Raises an error if any host value cannot be mapped.
Called by Snakemake rule ``simplify_host``.
"""

import sys

import pandas as pd

# ---------------------------------------------------------------------------
# Snakemake interface
# ---------------------------------------------------------------------------
metadata_path = snakemake.input.metadata
out_metadata_path = snakemake.output.metadata
log_path = snakemake.log[0]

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
# Write output
# ---------------------------------------------------------------------------
meta.to_csv(out_metadata_path, sep="\t", index=False)
print("Done.")
