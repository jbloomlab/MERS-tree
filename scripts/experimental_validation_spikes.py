"""Extract spike protein sequences and mutations for experimental validation strains.

Reads a TSV of accessions to include, looks up their spike CDS nucleotide
sequences, translates to protein, computes mutations relative to a reference
accession, and writes an output TSV with ``spike_mutations`` and
``spike_protein_sequence`` columns added.

Called by Snakemake rule ``experimental_validation_spikes``.
"""

import re
import sys

import pandas as pd
from Bio import SeqIO

# ---------------------------------------------------------------------------
# Snakemake interface
# ---------------------------------------------------------------------------
strains_tsv_path = snakemake.input.strains_to_include
spike_cds_path = snakemake.input.spike_cds
out_tsv_path = snakemake.output.tsv
log_path = snakemake.log[0]
report_muts_from = snakemake.params.report_muts_from

sys.stdout = sys.stderr = open(log_path, "w")

# ---------------------------------------------------------------------------
# Read strains TSV
# ---------------------------------------------------------------------------
print("Reading strains to include...")
strains = pd.read_csv(strains_tsv_path, sep="\t", dtype=str)
print(f"  {len(strains)} strains to include.")
if "accession" not in strains.columns:
    raise ValueError(f"Strains TSV {strains_tsv_path!r} missing 'accession' column")

# ---------------------------------------------------------------------------
# Parse spike CDS FASTA into lookup dicts
# ---------------------------------------------------------------------------
print(f"Reading spike CDS from {spike_cds_path}...")
cds_by_acc = {}  # full accession (with version) -> SeqRecord
cds_by_bare = {}  # accession without version -> SeqRecord
for rec in SeqIO.parse(spike_cds_path, "fasta"):
    cds_by_acc[rec.id] = rec
    bare = re.sub(r"\.\d+$", "", rec.id)
    cds_by_bare[bare] = rec
print(f"  Parsed {len(cds_by_acc)} spike CDS sequences.")

# ---------------------------------------------------------------------------
# Look up CDS for each requested accession
# ---------------------------------------------------------------------------
print("Looking up spike CDS for each strain...")
cds_records = []
missing = []
for acc in strains["accession"]:
    if acc in cds_by_acc:
        cds_records.append(cds_by_acc[acc])
    else:
        bare = re.sub(r"\.\d+$", "", acc)
        if bare in cds_by_bare:
            cds_records.append(cds_by_bare[bare])
        else:
            missing.append(acc)

if missing:
    raise ValueError(
        f"The following accessions were not found in spike CDS FASTA: {missing}"
    )

# ---------------------------------------------------------------------------
# Translate to protein
# ---------------------------------------------------------------------------
print("Translating spike CDS to protein...")
proteins = []
for rec in cds_records:
    prot = str(rec.seq.translate())
    # Strip trailing stop codon if present
    if prot.endswith("*"):
        prot = prot[:-1]
    proteins.append(prot)

# ---------------------------------------------------------------------------
# Get reference protein and validate lengths
# ---------------------------------------------------------------------------
# Find the spike CDS of the accession that mutations are reported relative to
if report_muts_from in cds_by_acc:
    ref_rec = cds_by_acc[report_muts_from]
elif re.sub(r"\.\d+$", "", report_muts_from) in cds_by_bare:
    ref_rec = cds_by_bare[re.sub(r"\.\d+$", "", report_muts_from)]
else:
    raise ValueError(
        f"report_muts_from accession {report_muts_from!r} not found in spike CDS FASTA"
    )

ref_prot = str(ref_rec.seq.translate())
if ref_prot.endswith("*"):
    ref_prot = ref_prot[:-1]
ref_len = len(ref_prot)
print(f"  Reference protein ({report_muts_from}): {ref_len} aa")

for acc, prot in zip(strains["accession"], proteins):
    if len(prot) != ref_len:
        raise ValueError(
            f"Protein for {acc} has length {len(prot)} but reference "
            f"{report_muts_from} has length {ref_len}"
        )

# ---------------------------------------------------------------------------
# Compute mutations relative to reference
# ---------------------------------------------------------------------------
print(f"Computing mutations relative to {report_muts_from}...")
mutation_strings = []
for acc, prot in zip(strains["accession"], proteins):
    muts = []
    for i, (ref_aa, query_aa) in enumerate(zip(ref_prot, prot)):
        if ref_aa != query_aa:
            muts.append(f"{ref_aa}{i + 1}{query_aa}")
    mut_str = " ".join(muts)
    if muts:
        print(f"  {acc}: {mut_str}")
    else:
        print(f"  {acc}: (no mutations)")
    mutation_strings.append(mut_str)

# ---------------------------------------------------------------------------
# Add columns and write output
# ---------------------------------------------------------------------------
strains["spike_mutations"] = mutation_strings
strains["spike_protein_sequence"] = proteins

strains.to_csv(out_tsv_path, sep="\t", index=False)
print(f"\nWrote {len(strains)} rows to {out_tsv_path}")
print("Done.")
