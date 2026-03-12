# MERS-CoV Phylogenetic Tree

Build phylogenetic trees for MERS-CoV genome and spike protein sequences, exported as Auspice JSONs for [Nextstrain](https://nextstrain.org/) visualization.

## Setup

Create the conda environment:

```bash
conda env create -f environment.yml
```

## Running the workflow

```bash
snakemake --software-deployment-method conda -j1
```

## Pipeline steps

1. **Download sequences** – download all MERS-CoV genomes and CDS from NCBI GenBank using `datasets` CLI (taxonomy ID 1335626).
2. **Extract raw data** – unzip and extract metadata TSV from the downloaded dataset.
3. **Parse and organize** – filter full-length genomes, extract S CDS, clean metadata, and generate a summary report.
4. **Filter sequences** – remove lab-passaged sequences and those without collection dates.
5. **Align** – align sequences with `augur align` against GenBank reference.
6. **Tree** – infer maximum-likelihood tree with `augur tree` (IQ-TREE).
7. **Refine** – build timetree with `augur refine`.
8. **Ancestral** – infer ancestral nucleotide sequences with `augur ancestral`.
9. **Translate** – translate nucleotide mutations to amino acid mutations with `augur translate`.
10. **Export** – export Auspice JSON with `augur export v2`.

## Output

Auspice JSONs are written to `auspice/MERS-tree_genome.json` and `auspice/MERS-tree_spike.json`.
