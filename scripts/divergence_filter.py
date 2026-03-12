"""Filter aligned sequences by pairwise divergence from the reference.

Computes fractional divergence of each aligned sequence from the reference
(read from GenBank file), prints the distribution, and optionally filters
sequences exceeding a threshold.

Called by Snakemake rule ``divergence_filter``.
"""

import sys

import numpy as np
import pandas as pd
from Bio import SeqIO

# ---------------------------------------------------------------------------
# Snakemake interface
# ---------------------------------------------------------------------------
alignment_path = snakemake.input.alignment
metadata_path = snakemake.input.metadata
reference_gb_path = snakemake.input.reference_gb

out_alignment_path = snakemake.output.alignment
out_metadata_path = snakemake.output.metadata

max_divergence = snakemake.params.max_reference_divergence
# Convert None/null to None
if max_divergence is not None:
    max_divergence = float(max_divergence)

log_path = snakemake.log[0]

sys.stdout = sys.stderr = open(log_path, "w")

# ---------------------------------------------------------------------------
# Read reference sequence from GenBank
# ---------------------------------------------------------------------------
print("Reading reference sequence from GenBank...")
ref_record = SeqIO.read(reference_gb_path, "genbank")
ref_seq = str(ref_record.seq).upper()
ref_len = len(ref_seq)
print(f"  Reference: {ref_record.id}, length {ref_len} bp")

# ---------------------------------------------------------------------------
# Read alignment and metadata
# ---------------------------------------------------------------------------
print("Reading alignment...")
alignment = {rec.id: rec for rec in SeqIO.parse(alignment_path, "fasta")}
print(f"  Aligned sequences: {len(alignment)}")

print("Reading metadata...")
meta = pd.read_csv(metadata_path, sep="\t", dtype=str)
print(f"  Metadata rows: {len(meta)}")

# ---------------------------------------------------------------------------
# Compute divergence from reference for each sequence
# ---------------------------------------------------------------------------
print("\nComputing divergence from reference...")

divergences = {}
for acc, rec in alignment.items():
    seq = str(rec.seq).upper()
    # Compare at positions where both reference and sequence are non-gap ACTG
    n_compared = 0
    n_diff = 0
    for r, s in zip(ref_seq, seq):
        if r in "ACTG" and s in "ACTG":
            n_compared += 1
            if r != s:
                n_diff += 1
    divergences[acc] = n_diff / n_compared if n_compared > 0 else float("nan")

div_values = np.array(list(divergences.values()))
div_values_finite = div_values[np.isfinite(div_values)]

percentiles = [25, 50, 75, 90, 95, 99, 99.9]
print("  Divergence from reference distribution:")
print(f"      min: {div_values_finite.min():.6f}")
for p in percentiles:
    print(f"    {p:5.1f}th percentile: {np.percentile(div_values_finite, p):.6f}")
print(f"      max: {div_values_finite.max():.6f}")

# ---------------------------------------------------------------------------
# Filter if threshold is set
# ---------------------------------------------------------------------------
if max_divergence is not None:
    n_before = len(alignment)
    drop_accs = {
        acc for acc, d in divergences.items() if d > max_divergence or np.isnan(d)
    }
    print(f"\n  Filtering sequences with divergence > {max_divergence}")
    print(f"  Dropping {len(drop_accs)} of {n_before} sequences")
    for acc in drop_accs:
        del alignment[acc]
    print(f"  Sequences remaining: {len(alignment)}")

    kept_divs = np.array([divergences[acc] for acc in alignment])
    print("  Divergence distribution after filtering:")
    print(f"      min: {kept_divs.min():.6f}")
    for p in percentiles:
        print(f"    {p:5.1f}th percentile: {np.percentile(kept_divs, p):.6f}")
    print(f"      max: {kept_divs.max():.6f}")
else:
    print("\n  No divergence threshold set, keeping all sequences")

# ---------------------------------------------------------------------------
# Filter metadata to match remaining sequences
# ---------------------------------------------------------------------------
kept_accs = set(alignment)
meta_filtered = meta[meta["accession"].isin(kept_accs)].copy()
print(f"  Metadata rows remaining: {len(meta_filtered)}")

# ---------------------------------------------------------------------------
# Write outputs
# ---------------------------------------------------------------------------
print("\nWriting outputs...")
with open(out_alignment_path, "w") as f:
    SeqIO.write(list(alignment.values()), f, "fasta")

meta_filtered.to_csv(out_metadata_path, sep="\t", index=False)

print("Done.")
