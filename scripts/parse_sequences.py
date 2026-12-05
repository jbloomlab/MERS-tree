"""Parse and organize MERS-CoV sequences downloaded from NCBI.

This script is called by Snakemake rule ``parse_and_organize``. It:
1. Reads raw genome FASTA and metadata TSV.
2. Classifies sequences as full-genome (>= min_genome_length) vs partial.
3. Extracts Spike CDS from the CDS FASTA (case-insensitive match on gene name).
4. Renames FASTA headers to accession-only.
5. Cleans metadata columns.
6. Writes organized outputs and a download summary report.
"""

import re
import sys
from collections import Counter
from datetime import date

import numpy as np
import pandas as pd
from Bio import SeqIO

# ---------------------------------------------------------------------------
# Snakemake interface
# ---------------------------------------------------------------------------
raw_genomes_path = snakemake.input.genomes
raw_cds_path = snakemake.input.cds
raw_metadata_path = snakemake.input.metadata

out_genomes_path = snakemake.output.genomes
out_s_cds_path = snakemake.output.s_cds
out_metadata_path = snakemake.output.metadata
out_summary_path = snakemake.output.summary

min_length = int(snakemake.params.min_length)
min_spike_length = int(snakemake.params.min_spike_length)
max_ambiguous_frac = float(snakemake.params.max_ambiguous_frac)

log_path = snakemake.log[0]

# Redirect stdout/stderr to log file
sys.stdout = sys.stderr = open(log_path, "w")

# ---------------------------------------------------------------------------
# Helper: extract accession from an NCBI FASTA header
# ---------------------------------------------------------------------------

_ACC_RE = re.compile(r"^>?(\S+)")


def extract_accession(header: str) -> str:
    """Return the first whitespace-delimited token (the accession)."""
    m = _ACC_RE.match(header)
    return m.group(1) if m else header.split()[0]


_ACTG = set("ACTGactg")


def ambiguous_frac(seq) -> float:
    """Return fraction of non-ACTG characters in a sequence."""
    seq_str = str(seq)
    if len(seq_str) == 0:
        return 0.0
    n_ambiguous = sum(1 for c in seq_str if c not in _ACTG)
    return n_ambiguous / len(seq_str)


# ---------------------------------------------------------------------------
# 1. Read raw metadata
# ---------------------------------------------------------------------------
print("Reading raw metadata...")
meta = pd.read_csv(raw_metadata_path, sep="\t", dtype=str)
print(f"  Raw metadata rows: {len(meta)}")

# Standardise column names to lowercase with underscores
meta.columns = [
    c.strip().lower().replace("-", "_").replace(" ", "_") for c in meta.columns
]

# Ensure accession column exists
if "accession" not in meta.columns:
    raise ValueError(
        f"Expected 'accession' column in metadata. Got: {list(meta.columns)}"
    )

# ---------------------------------------------------------------------------
# 2. Read raw genome FASTA and classify by length
# ---------------------------------------------------------------------------
print("Reading raw genome FASTA...")
genome_records = list(SeqIO.parse(raw_genomes_path, "fasta"))
print(f"  Total genome records: {len(genome_records)}")

# Build accession-keyed dict; rename headers to accession only
genome_by_acc = {}
for rec in genome_records:
    acc = extract_accession(rec.id)
    rec.id = acc
    rec.name = ""
    rec.description = acc
    genome_by_acc[acc] = rec

lengths = np.array([len(rec.seq) for rec in genome_by_acc.values()])
percentiles = [0.1, 1, 10, 25, 50, 75, 90, 99, 99.9]
print("  Sequence length distribution:")
for p in percentiles:
    print(f"    {p:5.1f}th percentile: {np.percentile(lengths, p):.0f} bp")

full_genomes = {
    acc: rec for acc, rec in genome_by_acc.items() if len(rec.seq) >= min_length
}
partial_genomes = {
    acc: rec for acc, rec in genome_by_acc.items() if len(rec.seq) < min_length
}
print(f"  Full genomes (>= {min_length} bp): {len(full_genomes)}")
print(f"  Partial sequences (< {min_length} bp): {len(partial_genomes)}")

# Drop genomes with too many ambiguous nucleotides
ambig_genomes = {
    acc
    for acc, rec in full_genomes.items()
    if ambiguous_frac(rec.seq) > max_ambiguous_frac
}
if ambig_genomes:
    print(
        f"  Dropping {len(ambig_genomes)} genomes with >{max_ambiguous_frac:.1%} ambiguous nucleotides"
    )
    for acc in ambig_genomes:
        del full_genomes[acc]
print(f"  Full genomes after ambiguous filter: {len(full_genomes)}")

# ---------------------------------------------------------------------------
# 3. Extract spike CDS sequences
# ---------------------------------------------------------------------------
print("\nExtracting spike CDS sequences...")


def extract_cds_accession(description: str) -> str:
    """Extract the parent genome accession from a CDS FASTA header.

    Handles formats:
    - ``lcl|ACCESSION_cds_PROTID_N [gene=...] ...``
    - ``ACCESSION.VERSION:start-end protein name [organism=...]``
    """
    lcl_match = re.match(r"lcl\|([^_\s]+)", description)
    if lcl_match:
        return lcl_match.group(1)
    acc = extract_accession(description)
    acc = acc.split(":")[0]
    return acc


def extract_cds_name(description: str) -> str:
    """Extract the gene/protein name from a CDS FASTA header.

    Returns the plain-text name between accession and first '[' bracket,
    lowercased and stripped.
    """
    # Get text after first whitespace, before first '['
    match = re.match(r"[^\s]+\s+(.+?)(?:\s*\[|$)", description)
    if match:
        return match.group(1).strip().lower()
    return description.lower()


# Names considered spike
SPIKE_NAMES = {
    "s",
    "s protein",
    "spike",
    "spike protein",
    "spike glycoprotein",
    "spike glycoproteinein",
    "surface glycoprotein",
    "truncated s protein",
}

cds_records = list(SeqIO.parse(raw_cds_path, "fasta"))
print(f"  Total CDS records: {len(cds_records)}")

# Classify each CDS as spike or non-spike by its plain-text name
spike_cds_by_acc: dict[str, list] = {}  # accession -> list of records
non_spike_name_counts: Counter = Counter()

for rec in cds_records:
    name = extract_cds_name(rec.description)
    acc = extract_cds_accession(rec.description)
    if name in SPIKE_NAMES:
        spike_cds_by_acc.setdefault(acc, []).append(rec)
    else:
        non_spike_name_counts[name] += 1

# Print non-spike CDS name counts for inspection
print("\n  Non-spike CDS names and counts:")
for name, count in sorted(non_spike_name_counts.items(), key=lambda x: -x[1]):
    print(f"    {name}: {count}")

# Handle accessions with multiple spike CDS records (keep longest)
print(f"\n  Accessions with spike CDS records: {len(spike_cds_by_acc)}")
multi_spike_accs = {acc for acc, recs in spike_cds_by_acc.items() if len(recs) > 1}
if multi_spike_accs:
    print(
        f"  {len(multi_spike_accs)} accession(s) have multiple spike CDS fragments "
        f"(keeping longest): {sorted(multi_spike_accs)}"
    )

s_cds_by_acc = {}
for acc, recs in spike_cds_by_acc.items():
    rec = max(recs, key=lambda r: len(r.seq))
    rec.id = acc
    rec.name = ""
    rec.description = acc
    s_cds_by_acc[acc] = rec

print(f"  Spike CDS sequences extracted: {len(s_cds_by_acc)}")

# Print spike CDS length distribution before filtering
spike_lengths = np.array([len(rec.seq) for rec in s_cds_by_acc.values()])
print("  Spike CDS length distribution (before length filter):")
for p in percentiles:
    print(f"    {p:5.1f}th percentile: {np.percentile(spike_lengths, p):.0f} nt")

# Drop spike CDSs shorter than min_spike_length
short_spikes = {
    acc for acc, rec in s_cds_by_acc.items() if len(rec.seq) < min_spike_length
}
if short_spikes:
    print(
        f"  Dropping {len(short_spikes)} spike CDS shorter than {min_spike_length} nt"
    )
    for acc in short_spikes:
        del s_cds_by_acc[acc]
print(f"  Spike CDS sequences after length filter: {len(s_cds_by_acc)}")

# Drop spike CDSs with too many ambiguous nucleotides
ambig_spikes = {
    acc
    for acc, rec in s_cds_by_acc.items()
    if ambiguous_frac(rec.seq) > max_ambiguous_frac
}
if ambig_spikes:
    print(
        f"  Dropping {len(ambig_spikes)} spike CDS with >{max_ambiguous_frac:.1%} ambiguous nucleotides"
    )
    for acc in ambig_spikes:
        del s_cds_by_acc[acc]
print(f"  Spike CDS sequences after ambiguous filter: {len(s_cds_by_acc)}")

# ---------------------------------------------------------------------------
# 4. Clean metadata
# ---------------------------------------------------------------------------
print("Cleaning metadata...")

# Standardise date format (keep only YYYY, YYYY-MM, or YYYY-MM-DD)
if "isolate_collection_date" in meta.columns:
    meta["isolate_collection_date"] = (
        meta["isolate_collection_date"].fillna("").str.strip()
    )

# Standardise host names
if "host_name" in meta.columns:
    meta["host_name"] = meta["host_name"].fillna("").str.strip()

# Flag full-genome vs partial
meta["is_full_genome"] = meta["accession"].isin(full_genomes).astype(str)

# Flag whether Spike CDS is available
meta["has_spike_cds"] = meta["accession"].isin(s_cds_by_acc).astype(str)

# ---------------------------------------------------------------------------
# 5. Write output files
# ---------------------------------------------------------------------------
print("Writing output files...")

# Genomes FASTA (full-length only)
with open(out_genomes_path, "w") as f:
    SeqIO.write(list(full_genomes.values()), f, "fasta")
print(f"  Wrote {len(full_genomes)} genome sequences to {out_genomes_path}")

# Spike CDS FASTA
with open(out_s_cds_path, "w") as f:
    SeqIO.write(list(s_cds_by_acc.values()), f, "fasta")
print(f"  Wrote {len(s_cds_by_acc)} Spike CDS sequences to {out_s_cds_path}")

# Metadata TSV
meta.to_csv(out_metadata_path, sep="\t", index=False)
print(f"  Wrote {len(meta)} metadata rows to {out_metadata_path}")

# ---------------------------------------------------------------------------
# 6. Generate download summary
# ---------------------------------------------------------------------------
print("\nGenerating download summary...")

download_date = date.today().isoformat()

# Host breakdown (host_name was already filled with "" for missing hosts above)
host_counts = Counter(
    meta.get("host_name", pd.Series(dtype=str)).replace("", "unknown").fillna("unknown")
)

# Geographic breakdown
geo_col = (
    "geographic_region"
    if "geographic_region" in meta.columns
    else "geographic_location"
)
geo_counts = Counter(meta.get(geo_col, pd.Series(dtype=str)).fillna("unknown"))

# Lab-passaged count
lab_host_count = 0
if "is_lab_host" in meta.columns:
    lab_host_count = int((meta["is_lab_host"].str.lower() == "true").sum())

summary_lines = [
    "MERS-CoV Sequence Download Summary",
    "=" * 40,
    f"Download date: {download_date}",
    "",
    "Sequence counts (the kept counts are after the ambiguity and length filters,",
    "so they do not sum to the total downloaded):",
    f"  Total MERS-CoV sequences downloaded: {len(genome_by_acc)}",
    f"  Partial sequences dropped (< {min_length} bp): {len(partial_genomes)}",
    f"  Full genomes kept (>= {min_length} bp, "
    f"<= {max_ambiguous_frac:.1%} ambiguous): {len(full_genomes)}",
    f"  Spike CDS sequences kept (>= {min_spike_length} bp, "
    f"<= {max_ambiguous_frac:.1%} ambiguous): {len(s_cds_by_acc)}",
    "",
    "Host species breakdown:",
]
for host, count in sorted(host_counts.items(), key=lambda x: -x[1]):
    summary_lines.append(f"  {host}: {count}")

summary_lines.extend(
    [
        "",
        "Geographic distribution:",
    ]
)
for geo, count in sorted(geo_counts.items(), key=lambda x: -x[1]):
    summary_lines.append(f"  {geo}: {count}")

summary_lines.extend(
    [
        "",
        f"Lab-passaged sequences: {lab_host_count}",
        "",
        "Output files:",
        f"  {out_genomes_path}",
        f"  {out_s_cds_path}",
        f"  {out_metadata_path}",
    ]
)

summary_text = "\n".join(summary_lines) + "\n"

with open(out_summary_path, "w") as f:
    f.write(summary_text)

print(summary_text)
print("Done.")
