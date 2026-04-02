# MERS-CoV Phylogenetic Tree – Claude Code Notes

## Project structure
- `Snakefile` – Snakemake workflow
- `config.yaml` – pipeline configuration (taxon ID, tree definitions, thresholds, phenotype settings)
- `environment.yml` – conda environment (`MERS-tree`)
- `pyproject.toml` – project metadata and ruff configuration
- `scripts/` – Python scripts called by Snakemake rules
- `data/reference/` – GenBank reference files (genome.gb, spike.gb)
- `data/mutation_effects/` – spike mutation effects TSV (columns: site, wildtype, mutant, phenotype, effect)
- `data/accession_annotations/` – per-accession annotation TSVs (e.g., outbreak labels)
- `data/auspice_config/` – Auspice configuration and description
- `data/mask/` – BED files for masking alignment regions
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
- Spike phenotype effects (entry, escape) are scored as additive sums of per-mutation effects and displayed as colorings on both trees.
- The mutation effects TSV has no `protein` column — the spike gene name (`S`) is provided via config and added internally by `score_mutation_effects.py`.
- Both genome and spike trees use the same global `spike_mutation_effects` and `spike_phenotypes` config.
- For genome trees, only spike gene mutations are used for phenotype scoring (other genes are ignored).
- The `add_country` rule derives a `country` column from `location` by splitting at `:` and taking the leading value.
- `accession_annotations` in config maps annotation names to TSVs; each TSV must have `accession` and `annotation_name` columns. Accession matching ignores version suffixes (e.g., `.1`). Set to `null` or `{}` to skip.
- Annotation columns are added to metadata and exported as categorical color-by options in Auspice.
- `remove_multi_accessions` per tree config: path to a TSV with `representative_accession` and `other_accessions` columns, or `false` to skip. When set, removes duplicate accessions from the same subject, keeping the representative (or first available other if representative is absent).
- `experimental_validation_spikes` in config: specifies a `strains_to_include` TSV (must have `accession` column), an `output_tsv` path, and a `report_muts_from` accession. The `experimental_validation_spikes` rule translates spike CDS sequences to protein, checks all are the same length as the reference, computes mutations (e.g., `Q833R`), and writes a TSV with `spike_mutations` and `spike_protein_sequence` columns added.

### Conditional pipeline steps
- When a pipeline step is optional based on config (e.g., `mask`, `remove_multi_accessions`, `annotate_accessions`), use this pattern:
  - The config file must be a proper Snakemake `input` (not `params`) so changes to it trigger re-runs.
  - The conditional rule only runs when the config value is truthy.
  - Downstream rules use inline conditional lambdas to select the right upstream output, e.g.: `lambda wc: "path_a" if config["trees"][wc.tree]["some_flag"] else "path_b"`.
  - **Never** pass optional input files as `params` — Snakemake won't track them as dependencies and won't re-run when they change.
- Use direct key access (`config["key"]`) for config keys that are expected to exist, not `.get()`. This ensures a clear `KeyError` if a required key is missing rather than a silent `None`.

## Maintenance instructions
- **Keep CLAUDE.md and README.md updated** when adding rules, scripts, config fields, or changing the pipeline structure.
- **Fail fast**: scripts should validate inputs early and raise clear errors on unexpected data. Prefer assertions and explicit `ValueError` over silent fallbacks.
- **Lint and format before committing**:
  ```bash
  ruff check scripts/
  snakemake --lint
  black scripts/
  snakefmt Snakefile
  ```
  All tools are in the `MERS-tree` conda environment. `ruff` is configured in `pyproject.toml` with `snakemake` as a builtin (so `F821` is suppressed for `script:` rules). The only expected `snakemake --lint` warning is about the hardcoded `raw_dir` param in `extract_raw_data` — this is fine.
