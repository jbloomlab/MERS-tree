# MERS-CoV Phylogenetic Tree – Claude Code Notes

## Project structure
- `Snakefile` – Snakemake workflow
- `config.yaml` – pipeline configuration (taxon ID, tree definitions, thresholds)
- `environment.yml` – conda environment (`MERS-tree`)
- `scripts/` – Python scripts called by Snakemake rules
- `data/reference/` – GenBank reference files (genome.gb, spike.gb)
- `data/auspice_config/` – Auspice configuration and description
- `results/` – all pipeline outputs (gitignored)
- `auspice/` – exported Auspice JSONs for Nextstrain visualization

## Running the pipeline
```bash
snakemake --software-deployment-method conda -j1
```

## Key conventions
- All rules use `conda: "environment.yml"` and have `log:` directives.
- FASTA headers use accession as the sole identifier.
- Spike gene matching is case-insensitive (S, s, spike, Spike all match).
- MERS-CoV taxonomy ID: 1335626.
- Trees are built for both genome and spike using `{tree}` wildcard.
- No outgroups currently — trees use augur refine timetree with midpoint rooting.
- augur commands accept GenBank files directly (no GFF3 needed).
- `augur translate` reads all CDS features from GenBank when `--genes` is omitted.
