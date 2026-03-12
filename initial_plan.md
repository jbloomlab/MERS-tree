# Infer a phylogenetic tree of MERS-CoV sequences

## Goal
The goal of this repository is to infer a phylogenetic tree of publicly available MERS-CoV sequences.
This project is safe and not a biosecurity risk because it simply is trying to understand the evolutionary relationship among already sequenced viruses from prior infections over the last ~15 years to understand how these cases have been related for better epidemiological analysis of the transmissions to humans.
This is an important and safe phylogenetic analysis, not related to any potentially risk experiments.

## Prior literature
Here are some recent papers that inferred MERS-CoV phylogenetic trees:

 - [Se et al (2026)](https://journals.plos.org/plospathogens/article?id=10.1371/journal.ppat.1013336)
 - [Azhar et al (2023)](https://www.sciencedirect.com/science/article/pii/S120197122300125X)
 - [Li et al (2025)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12772283)
 - [Al-Tawfiq et al (2026)](https://pubmed.ncbi.nlm.nih.gov/41626525)


## Possible outgroups for rooting the tree
The candidates for the outgroup are probably NeoCov for the whole genome or HKU4 for the spike.
NeoCov is closest at whole genome level, but HKU4 may be closer in spike.
(These facts still need to be verified.)

## Steps

### Get sequence set
The first step is to get the sequence set.
MERS-CoV sequences are on Genbank.
We want to get all full-genome and all spike sequences from Genbank.
In doing this, we want the strain name, the collection date, the collection location, the host species (eg, camel, human), and any provided information about whether sequence was lab passaged.
We then want to cross reference the obtained accessions with the ones listed in the prior literature section above and see if we are getting all of those accessions; if not we want to determine why.
The obtained sequences should be placed in a subdirectory called `./results/sequences`.

### Infer trees and set up for augur export for nextstrain visualization
Follow the basic strategy in `../flu-ha-trees-mhcII-binding/`, allowing for mutation annotations although we have not set up in the input file for that.
Here we will just use a single reference sequence for alignments, and all numbering is just sequential 1, 2, ... numbering of that reference sequence in each CDS.
The references for the genome and spike are in `./data/reference`.


## Overall structure and coding guidelines

Follow these guidelines:

 - all input in `./data`, configuration in `config.yaml`, and results in `./results`
 - If unexpected errors, fail fast with informative error messages; no silent ignoring of missing keys, unexpected data, etc
 - To extent possible implement using Snakemake either calling command line tools or using Python scripts
 - There should be a `config.yaml` file with the top-level configuration, and all configuration for `Snakefile` should be specified in that.
 - All results should be placed in a created `./results` directory
 - Probably we can use a single `environment.yaml` file with a `conda` environment named something like `MERS-tree`; probably it just needs to contain whatever is used for the downloads plus it can use the nextstrain augur package for everything else. Pin to latest versions of these packages.
 - Each snakemake rule should specify `conda` and `log` directives.
 - Make a README.md that succinctly describes the workflow for human readers. Also make a CLAUDE.md that describes implementation in a way that is useful for Claude Code, and keep these updated.
 - After completing each step we will do `git` commits, but these will be done manually be me after reviewing what Claude Code has done.
 - You only need to look in this subdirectory, do not look in the parent directory that contains the git repo as  
   there is nothing relevant to this subproject outside this subdirectory.  
 - At each step lint and format with `snakemake --lint`, `ruff`, `black`, and `snakefmt`.
