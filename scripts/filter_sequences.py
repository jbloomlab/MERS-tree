"""Filter sequences before tree building.

Removes sequences without FASTA records, lab-passaged sequences, and
sequences without collection dates.
Called by Snakemake rule ``filter_sequences``.
"""

import sys

import pandas as pd
from Bio import SeqIO

# ---------------------------------------------------------------------------
# Snakemake interface
# ---------------------------------------------------------------------------
sequences_path = snakemake.input.sequences
metadata_path = snakemake.input.metadata

out_sequences_path = snakemake.output.sequences
out_metadata_path = snakemake.output.metadata

log_path = snakemake.log[0]

sys.stdout = sys.stderr = open(log_path, "w")

# ---------------------------------------------------------------------------
# Read inputs
# ---------------------------------------------------------------------------
print("Reading metadata...")
meta = pd.read_csv(metadata_path, sep="\t", dtype=str)
print(f"  Total metadata rows: {len(meta)}")

print("Reading sequences...")
records = {rec.id: rec for rec in SeqIO.parse(sequences_path, "fasta")}
print(f"  Total sequences: {len(records)}")

# ---------------------------------------------------------------------------
# First restrict to accessions that have a FASTA record
# ---------------------------------------------------------------------------
has_fasta = meta["accession"].isin(records)
n_no_fasta = (~has_fasta).sum()
print(f"  Metadata rows without a FASTA record: {n_no_fasta}")
meta = meta[has_fasta].copy()
print(f"  Metadata rows with a FASTA record: {len(meta)}")

# ---------------------------------------------------------------------------
# Apply additional filters
# ---------------------------------------------------------------------------
keep = pd.Series(True, index=meta.index)

# Remove lab-passaged sequences
if "is_lab_host" in meta.columns:
    lab_mask = meta["is_lab_host"].str.lower() == "true"
    n_lab = lab_mask.sum()
    keep &= ~lab_mask
    print(f"  Removing {n_lab} lab-passaged sequences")

# Remove sequences with no collection date
if "isolate_collection_date" in meta.columns:
    no_date_mask = meta["isolate_collection_date"].fillna("").str.strip() == ""
    n_no_date = no_date_mask.sum()
    keep &= ~no_date_mask
    print(f"  Removing {n_no_date} sequences without collection date")

meta_filtered = meta[keep].copy()
print(f"  Sequences remaining after filtering: {len(meta_filtered)}")

# ---------------------------------------------------------------------------
# Build filtered sequence list
# ---------------------------------------------------------------------------
filtered_records = [records[acc] for acc in meta_filtered["accession"]]

# ---------------------------------------------------------------------------
# Select and rename metadata columns
# ---------------------------------------------------------------------------
column_map = {
    "accession": "accession",
    "isolate_lineage": "strain",
    "isolate_collection_date": "date",
    "geographic_location": "location",
    "geographic_region": "region",
    "host_name": "host",
}
missing_cols = [c for c in column_map if c not in meta_filtered.columns]
if missing_cols:
    raise ValueError(f"Expected metadata columns not found: {missing_cols}")
meta_filtered = meta_filtered[list(column_map)].rename(columns=column_map)
print(f"  Output metadata columns: {list(meta_filtered.columns)}")

# ---------------------------------------------------------------------------
# Write outputs
# ---------------------------------------------------------------------------
print("Writing filtered outputs...")
with open(out_sequences_path, "w") as f:
    SeqIO.write(filtered_records, f, "fasta")

meta_filtered.to_csv(out_metadata_path, sep="\t", index=False)

print("Done.")
