# MERS-CoV phylogenetic trees annotated by spike phenotypes

Builds phylogenetic trees for MERS-CoV genome and spike protein sequences, exported as Auspice JSONs for [Nextstrain](https://nextstrain.org/) visualization.
These trees are annotated by the experimentally measured effects of spike mutations from pseudovirus deep mutational scanning, and branches are also annotated by whether they represent like human infections of human-to-human transmission.

Maintained by Jesse Bloom and Wenlin Ren in the [Bloom lab](https://jbloomlab.org/).

## Overview

### Phylogenetic trees
Four sets of trees are built, with the Auspice JSONs stored in [./auspice/](auspice):

 - *spike-unique*: tree of spike coding sequences after attempting to remove duplicate accessions for same biological sample (so to extent possible each sequence represents a unique biological sample).
 - *genome-unique*: tree of full-genome sequences after attempting to remove duplicate accessions for same biological sample (so to extent possible each sequence represents a unique biological sample).
 - *spike-all*: tree of spike coding sequences with all accessions, duplicates for same sample not removed.
 - *genome-all*: tree of full-genome sequences with all accessions, duplicates for same sample not removed.

Generally you should prefer the *spike-unique* or *genome-unique* trees unless you have a good reason for wanting to view all accessions without sample-level-duplicates removed.
The genome trees have more resolution (since they are full genome sequences), but a substantial number of samples have only had spike sequences, so the spike trees have more samples overall; therefore both the *spike-unique* and *genome-unique* trees can be useful.

When you visualize the trees, you can color them by various properties using the *Color By* dropdown including:
 - *Host* - camel or human
 - *Genotype* - identity at different nucleotide or amino acid sites
 - *outbreak* - whether sequences are from the 2014 Jeddah or 2015 South Korea human outbreaks
 - Effects of constituent spike mutations on binding to camel DPP4 or neutralization by anti-RBD sera as measured by pseudovirus deep mutational scanning of the EMC/2012 strain:
   + *total effect* - additive sum of mutation effects
   + *max magnitude effect* - effect of max magnitude mutation
   + *max magnitude mutation* - mutation with maximum effect

You can also use the *Branch Labels* to label branches by the amino-acid mutations on them, or whether they are classified as human-to-human (H2H) versus non-H2H, or human versus non-human (see below for how these are determined); note you may need to click *Show all labels* to label all branches.
These branch labels make the most sense if you set the branch lengths to *DIVERGENCE* rather than *TIME*.

### Analysis of mutations representing branches that are human-to-human or human
We classify all branches on the tree in one of two categorizations:
 - H2H (human-to-human) versus non-H2H: does a branch likely represent human-to-human transmission?
 - human versus non-human: does branch likely represent transmission to a human from any source?

In making these classifications, we are conservative keeping in mind that the vast majority of MERS-CoV evolution and transmission occurs in camels, and available sequences from the relatively rare human cases are vastly overrepresented relative to sequences from the much more common camel cases. So the classifications are made as follows (note that we only classify branches with >= 1 mutation):

 - Branches are classified as H2H as follows:
   + We partition nodes of the tree into identical sequence clustered by taking the connected components of teh subgraph in which only zero-mutation branches are retained as edges; every node belongs to exactly one cluster and clusters contain one more identical sequences.
   + If a branch connects to a tip node *T* and *T* is annotated as human, then we trace back up the tree on branches from *T* looking for an parent cluster *C_P* that is different from *T*'s cluster *C_T* and contains at least one tip node. We terminate the track back after traversing to at most *max_parent_clusters* (set in [config.yaml](config.yaml). If we find an parent cluster *C_P* before terminating the trace back, we call the non-zero mutation branches connecting *C_P* to *T* as H2H if *C_P* contains at least one tip node classified as human and with a collection date within *max_time_interval_days* of the collection date of *T*. If this condition does not occur, we classify the branch as non-H2H.
   + This algorithm effectively only categorizes as H2H when two sequences with close collection dates are connected as parent-daughter, and so is a conservative criteria for finding H2H transmission.

 - Branches are classified as human if they lead to a human tip node, or to a monophyletic clade of sequences for which all tips are human.

So the H2H criteria is stricter than the human criteria.

In [./results/trees/](results/trees), there is a list of mutations classified as H2H / non-H2H and human / non-human for each tree, as well as analysis of the properties of these two different classes of mutations and plots showing the experimentally measured (pseudovirus deep mutational scanning) effects of the spike mutations in each class. For instance:

  - all mutations on branches classified as human versus non-human:
    + [for *spike-unique* tree](results/trees/spike-unique/human_mutation_list.tsv)
    + [for *genome-unique* tree](results/trees/genome-unique/human_mutation_list.tsv)
  - all mutations on branches classified as H2H versus non-H2H:
    + [for *spike-unique* tree](results/trees/spike-unique/h2h_mutation_list.tsv)
    + [for *genome-unique* tree](results/trees/genome-unique/h2h_mutation_list.tsv)
  - statistical analysis of mutations on human versus non-human branches:
    + [for *spike-unique* tree](results/trees/spike-unique/human_analysis_report.txt)
    + [for *genome-unique* tree](results/trees/genome-unique/human_analysis_report.txt)
  - statistical analysis of mutations on H2H versus non-H2H branches:
    + [for *spike-unique* tree](results/trees/spike-unique/h2h_analysis_report.txt)
    + [for *genome-unique* tree](results/trees/genome-unique/h2h_analysis_report.txt)
  - distribution of mutation effects (as measured in pseudovirus deep mutational scanning) for human versus non-human branches:
    + [for *spike-unique* tree](results/trees/spike-unique/human_effect_dist.svg)
    + [for *genome-unique* tree](results/trees/genome-unique/human_effect_dist.svg)
  - distribution of mutation effects (as measured in pseudovirus deep mutational scanning) for H2H versus non-H2H branches:
    + [for *spike-unique* tree](results/trees/spike-unique/h2h_effect_dist.svg)
    + [for *genome-unique* tree](results/trees/genome-unique/h2h_effect_dist.svg)

Note that all of these plots and analyses refer to the **number of unique mutation occurrences on branches**, not the the final mutation counts in the alignment. So if a mutation occurs on a branch that leads to multiple tip nodes, it just counts once. This is the correct way to do statistics on a phylogenetic tree: count mutation occurrences, not alignment counts (eg, see [Bloom and Neher (2023)](https://academic.oup.com/ve/article/9/2/vead055/7265011)).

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
All results are placed in `./results`; most results are not tracked in this repo.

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
16. **Classify H2H branches** - classify branches as H2H or non-H2H depending on if they represent likely human to human transmission, and catalog mutations on each type of branch.
17. **Classify human branches** - classify branches as human or non-human depending on if they represent lead to human nodes or clades, and catalog mutations on each type of branch.
18. **Analyze mutations on branch types** - analys differences in counts and effects of mutations on human vs non-human or H2H versus non-H2H branches.
19. **Score mutation effects** – compute cumulative spike amino acid mutations from root to each node and score each phenotype (e.g., entry, escape) as additive sums of per-mutation effects.
20. **Generate phenotype auspice config** – create auspice color scale configuration for phenotype scores.
21. **Generate annotation auspice config** – create auspice categorical coloring configuration for accession annotations.
22. **Export** – export Auspice JSON with `augur export v2`, including phenotype and annotation colorings.
23. **Experimental validation spikes** – translate spike CDS sequences for selected strains to protein, compute mutations relative to a reference accession, and write a TSV with protein sequences and mutation annotations.
