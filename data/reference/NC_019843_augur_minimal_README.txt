NC_019843.3 minimal GenBank for Augur translate
================================================

Primary output:

  NC_019843_augur_minimal.gb

This is a full text GenBank file containing the 30,119-nt NC_019843.3 genome
sequence and a minimal Augur-friendly feature table.

It keeps only:

  - the full genome sequence
  - one source feature
  - simple CDS features with /gene tags

ORF1ab is intentionally split into two simple CDS features:

  orf1a   279..13433
  orf1b   13433..21514

This represents the original frameshifted GenBank join(279..13433,13433..21514)
in a way that avoids relying on Augur parsing a compound location with ribosomal
slippage. The split point 13433 is intentionally duplicated.

All CDS features:

  orf1a   279..13433     ORF1a polyprotein
  orf1b   13433..21514   ORF1b frameshift region
  S       21456..25517   spike glycoprotein
  ORF3    25532..25843   NS3 protein
  ORF4a   25852..26181   NS4A protein
  ORF4b   26093..26833   NS4B protein
  ORF5    26840..27514   NS5 protein
  E       27590..27838   envelope protein
  M       27853..28512   membrane glycoprotein
  N       28566..29807   nucleocapsid phosphoprotein
  ORF8b   28762..29100   ORF8b protein; internal ORF in N

Example Augur usage:

  augur translate \
    --tree tree.nwk \
    --ancestral-sequences nt_muts.json \
    --reference-sequence NC_019843_augur_minimal.gb \
    --genes orf1a orf1b S ORF3 ORF4a ORF4b ORF5 E M N ORF8b \
    --output-node-data aa_muts.json

Alternatively, use the included gene list:

  augur translate \
    --tree tree.nwk \
    --ancestral-sequences nt_muts.json \
    --reference-sequence NC_019843_augur_minimal.gb \
    --genes NC_019843_augur_genes.txt \
    --output-node-data aa_muts.json

Optional generator:

  make_nc019843_augur_genbank.py

The generator script can recreate NC_019843_augur_minimal.gb from NCBI EFetch
or DDBJ getentry, or from a local FASTA passed with --input-fasta.
