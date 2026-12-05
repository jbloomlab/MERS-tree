"""Remove duplicate accessions when multiple sequences come from the same subject.

Reads a TSV with columns ``representative_accession``, ``other_accessions``
(comma-separated), and for each row:
- If the representative accession is present in the current sequences, drop all
  other accessions.
- If the representative accession is absent, keep the first other accession that
  is present and drop the rest.

Called by Snakemake rule ``remove_multi_accessions``.
"""

import sys

import pandas as pd
from Bio import SeqIO

# ---------------------------------------------------------------------------
# Snakemake interface
# ---------------------------------------------------------------------------
sequences_path = snakemake.input.sequences
metadata_path = snakemake.input.metadata
multi_accessions_tsv = snakemake.input.multi_accessions_tsv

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

print(f"Reading multi-accession TSV: {multi_accessions_tsv}")
multi = pd.read_csv(multi_accessions_tsv, sep="\t", dtype=str)

for col in ("representative_accession", "other_accessions"):
    if col not in multi.columns:
        raise ValueError(
            f"Multi-accession TSV {multi_accessions_tsv!r} missing column {col!r}"
        )

# ---------------------------------------------------------------------------
# Build version-stripped lookup of present accessions
# ---------------------------------------------------------------------------
present_bare = {acc.split(".")[0] for acc in records}


def strip_version(acc):
    """Strip trailing version suffix (e.g., '.1') from an accession."""
    return acc.strip().split(".")[0]


# ---------------------------------------------------------------------------
# Determine accessions to remove
# ---------------------------------------------------------------------------
to_remove = set()

for _, row in multi.iterrows():
    rep = strip_version(row["representative_accession"])
    others = [strip_version(a) for a in row["other_accessions"].split(",")]

    if rep in present_bare:
        # Representative is present: remove all others
        removed = [a for a in others if a in present_bare]
        if removed:
            print(
                f"  Keeping representative {rep}, "
                f"removing {len(removed)} other(s): {', '.join(removed)}"
            )
        to_remove.update(removed)
    else:
        # Representative absent: keep first present other, remove rest
        present_others = [a for a in others if a in present_bare]
        if len(present_others) > 1:
            kept = present_others[0]
            dropped = present_others[1:]
            print(
                f"  Representative {rep} absent; "
                f"keeping first other {kept}, "
                f"removing {len(dropped)} other(s): {', '.join(dropped)}"
            )
            to_remove.update(dropped)
        elif len(present_others) == 1:
            print(
                f"  Representative {rep} absent; "
                f"only one other present ({present_others[0]}), keeping it."
            )

print(f"\nTotal accessions to remove: {len(to_remove)}")

# ---------------------------------------------------------------------------
# Filter metadata and sequences
# ---------------------------------------------------------------------------
meta["_accession_bare"] = meta["accession"].str.replace(r"\.\d+$", "", regex=True)
keep_mask = ~meta["_accession_bare"].isin(to_remove)
meta_filtered = meta[keep_mask].drop(columns=["_accession_bare"]).copy()

filtered_records = [
    rec for acc, rec in records.items() if strip_version(acc) not in to_remove
]

print(f"  Sequences after filtering: {len(filtered_records)}")
print(f"  Metadata rows after filtering: {len(meta_filtered)}")

# ---------------------------------------------------------------------------
# Write outputs
# ---------------------------------------------------------------------------
print("Writing filtered outputs...")
with open(out_sequences_path, "w") as f:
    SeqIO.write(filtered_records, f, "fasta")

meta_filtered.to_csv(out_metadata_path, sep="\t", index=False)

print("Done.")
