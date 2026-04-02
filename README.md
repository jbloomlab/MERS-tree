# MERS-CoV phylogenetic trees annotated by spike phenotypes

Builds phylogenetic trees for MERS-CoV genome and spike protein sequences, exported as Auspice JSONs for [Nextstrain](https://nextstrain.org/) visualization.
Maintained by Jesse Bloom and Wenlin Ren in the [Bloom lab](https://jbloomlab.org/).

## Input data and configuration

The configuration for the analysis is in [config.yaml](config.yaml).

That configuration points to some input data, which are in [./data/](data):

 - [data/reference](data/reference): reference sequences for genome and spike CDS, used for alignments and site numbering.
 - [data/mutation_effects](data/mutation_effects): effects of mutations from experimental measurements; used under additive model to predict spike phenotypes on the tree.
 - [data/auspice_config](data/auspice_config): configuration for JSONs for auspice trees.
 - [data/mask](data/mask): regions masked from alignments in tree building
 - [data/accession_annotations/](data/accession_annotations/): additional annotations for specific accessions:
   + [data/accession_annotations/outbreak_accessions.tsv](data/accession_annotations/outbreak_accessions.tsv): annotates accessions that are part of the 2014 Jeddah outbreak or 2015 South Korea outbreak (or direct exports from these outbreaks to other locations).
   + [data/accession_annotations/experimental_validation_accessions.tsv](data/accession_annotations/experimental_validation_accessions.tsv): annotates accessions chosen for experimental validations.
   + [data/accession_annotations/multi_subject_accessions.tsv](data/accession_annotations/multi_subject_accessions.tsv): file specifying when there are multiple accessions for a single subject (human or camel) that picks one representative one and marks the others as duplicates. This was assembled manually using rationale in the *notes* column.

## Results
All results are placed in `./results`, which is not tracked in this git repo.

The final tree JSONs, which can be visualized by uploading to [https://auspice.us/](https://auspice.us/), are placed in [./auspice/](auspice).

## Running the workflow
Create the conda environment in [environment.yml](environment.yml):

```bash
conda env create -f environment.yml
```

Activate the conda environment with

```bash
conda activate MERS-tree
```

and then run:

```bash
snakemake --software-deployment-method conda -j <n_cpus>
```

## Pipeline steps

1. **Download sequences** – download all MERS-CoV genomes and CDS from NCBI GenBank using `datasets` CLI (taxonomy ID 1335626).
2. **Extract raw data** – unzip and extract metadata TSV from the downloaded dataset.
3. **Parse and organize** – filter full-length genomes, extract S CDS, clean metadata, and generate a summary report.
4. **Filter sequences** – remove lab-passaged sequences and those without collection dates.
5. **Remove multi-accessions** *(conditional)* – when `remove_multi_accessions` is set for a tree, remove duplicate accessions from the same subject, keeping the representative accession (or the first available alternative).
6. **Align** – align sequences with `augur align` against GenBank reference.
7. **Divergence filter** – remove sequences with excessive divergence from the reference.
8. **Simplify host** – simplify host metadata (e.g., "Homo sapiens" to "human", "Camelus" to "camel").
9. **Add country** – derive a `country` column from `location` by splitting at `:` and taking the leading value.
10. **Annotate accessions** *(conditional)* – add per-accession annotations (e.g., outbreak labels) from external TSVs configured in `accession_annotations`; writes a summary of matched/unmatched accessions. Skipped when `accession_annotations` is null/empty.
11. **Mask** *(conditional)* – mask specified alignment regions (e.g., UTRs) using BED file. Skipped when `mask_bed` is null.
12. **Tree** – infer maximum-likelihood tree with `augur tree` (IQ-TREE).
13. **Refine** – build timetree with `augur refine`.
14. **Ancestral** – infer ancestral nucleotide sequences with `augur ancestral`.
15. **Translate** – translate nucleotide mutations to amino acid mutations with `augur translate`.
16. **Score mutation effects** – compute cumulative spike amino acid mutations from root to each node and score each phenotype (e.g., entry, escape) as additive sums of per-mutation effects.
17. **Generate phenotype auspice config** – create auspice color scale configuration for phenotype scores.
18. **Generate annotation auspice config** – create auspice categorical coloring configuration for accession annotations.
19. **Export** – export Auspice JSON with `augur export v2`, including phenotype and annotation colorings.
20. **Experimental validation spikes** – translate spike CDS sequences for selected strains to protein, compute mutations relative to a reference accession, and write a TSV with protein sequences and mutation annotations.
