"""Add a ``country`` column derived from ``location``.

Splits the location field at ``:`` and takes the leading value, which is
the country name.  Raises an error if the ``country`` column already exists.
Called by Snakemake rule ``add_country``.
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
# Read metadata
# ---------------------------------------------------------------------------
print("Reading metadata...")
meta = pd.read_csv(metadata_path, sep="\t", dtype=str)
print(f"  Rows: {len(meta)}")

if "country" in meta.columns:
    raise ValueError("'country' column already exists in metadata")

# ---------------------------------------------------------------------------
# Derive country from location
# ---------------------------------------------------------------------------
meta["country"] = meta["location"].str.split(":").str[0].str.strip()
print(f"  Country counts:\n{meta['country'].value_counts(dropna=False).to_string()}")

# ---------------------------------------------------------------------------
# Write output
# ---------------------------------------------------------------------------
meta.to_csv(out_metadata_path, sep="\t", index=False)
print("Done.")
