# MERS-CoV phylogenetic trees annotated by spike phenotypes

Builds phylogenetic trees for MERS-CoV genome and spike protein sequences, exported as Auspice JSONs for [Nextstrain](https://nextstrain.org/) visualization.
These trees are annotated by the experimentally measured effects of spike mutations from pseudovirus deep mutational scanning, and branches are also annotated by whether they likely represent human infections or human-to-human transmission.

Maintained by Jesse Bloom and Wenlin Ren in the [Bloom lab](https://jbloomlab.org/).

## Overview

### Phylogenetic trees
Four sets of trees are built for viewing, with the Auspice JSONs stored in [./auspice/](auspice):

 - *spike*: tree of spike coding sequences after attempting to remove duplicate accessions for same biological sample (so to extent possible each sequence represents a unique biological sample).
 - *genome*: tree of full-genome sequences after attempting to remove duplicate accessions for same biological sample (so to extent possible each sequence represents a unique biological sample).
 - *spike-all*: tree of spike coding sequences with all accessions, duplicates for same sample not removed.
 - *genome-all*: tree of full-genome sequences with all accessions, duplicates for same sample not removed.

Two further trees are built only as controls for the mutation counting, and are not intended for viewing (see [Supplementary robustness analyses](#supplementary-robustness-analyses-of-the-mutation-counts)):

 - *genome-topo-S*: the same alignment and sequences as *genome*, but with the topology inferred from the spike gene alone.
 - *genome-topo-noS*: the same alignment and sequences as *genome*, but with the topology inferred from the genome with spike masked out, so the tree uses no spike sequence at all.

The recommended trees to visualize are the *spike* and *genome* trees with only unique sequences, and they are available for viewing at the following Nextstrain Community Build links:

 - spike tree: [https://nextstrain.org/community/jbloomlab/MERS-tree/spike](https://nextstrain.org/community/jbloomlab/MERS-tree/spike)
 - full-genome tree: [https://nextstrain.org/community/jbloomlab/MERS-tree/genome](https://nextstrain.org/community/jbloomlab/MERS-tree/genome)

The *spike-all* and *genome-all* trees with all accessions (duplicates for the same sample not removed) are also available at the following links, but they are **not** recommended unless you have a good reason for wanting to view all accessions without sample-level duplicates removed:

 - spike tree with all accessions: [https://nextstrain.org/community/jbloomlab/MERS-tree/spike-all](https://nextstrain.org/community/jbloomlab/MERS-tree/spike-all)
 - full-genome tree with all accessions: [https://nextstrain.org/community/jbloomlab/MERS-tree/genome-all](https://nextstrain.org/community/jbloomlab/MERS-tree/genome-all)

The genome trees have more resolution (since they are full genome sequences), but a substantial number of samples have only had spike sequences, so the spike trees have more samples overall; therefore both the *spike* and *genome* trees can be useful.

When you visualize the trees, you can color them by various properties using the *Color By* dropdown including:
 - *Host* - camel or human
 - *Genotype* - identity at different nucleotide or amino acid sites
 - *outbreak* - whether sequences are from the 2014 Jeddah or 2015 South Korea human outbreaks
 - Effects of constituent spike mutations on binding to camel DPP4 or neutralization by anti-RBD sera as measured by pseudovirus deep mutational scanning of the EMC/2012 strain. The mutations of each node are those relative to the EMC/2012 reference strain in which the effects were measured (including the mutations that separate the inferred root of the tree from that reference):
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
   + We partition nodes of the tree into clusters of identical sequences by taking the connected components of the subgraph in which only zero-mutation branches are retained as edges; every node belongs to exactly one cluster, and clusters contain one or more identical sequences.
   + If a branch connects to a tip node *T* and *T* is annotated as human, then we trace back up the tree on branches from *T* looking for a parent cluster *C_P* that is different from *T*'s cluster *C_T* and contains at least one tip node. We terminate the trace back after traversing to at most *max_parent_clusters* (set in [config.yaml](config.yaml)). If we find a parent cluster *C_P* before terminating the trace back, we call the non-zero mutation branches connecting *C_P* to *T* as H2H if *C_P* contains at least one tip node classified as human and dated within *max_time_interval_days* of *T*. If this condition does not occur, we classify the branch as non-H2H.
   + The dates compared are the `numdate` values inferred by `augur refine`, which equal the collection date for the sequences whose collection date is complete, and are inferred within the reported range for the sequences dated only to a year or a month.
   + This algorithm effectively only categorizes as H2H when two sequences with close dates are connected as parent-daughter, and so is a conservative criterion for finding H2H transmission.

 - Branches are classified as human if they lead to a human tip node, or to a monophyletic clade of sequences for which all tips are human.

So the H2H criteria is stricter than the human criteria.

In [./results/trees/](results/trees), there is a list of mutations classified as H2H / non-H2H and human / non-human for each tree, as well as analysis of the properties of these two different classes of mutations and plots showing the experimentally measured (pseudovirus deep mutational scanning) effects of the spike mutations in each class. For instance:

  - all mutations on branches classified as human versus non-human:
    + [for *spike* tree](results/trees/spike/human_mutation_list.tsv)
    + [for *genome* tree](results/trees/genome/human_mutation_list.tsv)
  - all mutations on branches classified as H2H versus non-H2H:
    + [for *spike* tree](results/trees/spike/h2h_mutation_list.tsv)
    + [for *genome* tree](results/trees/genome/h2h_mutation_list.tsv)
  - statistical analysis of mutations on human versus non-human branches:
    + [for *spike* tree](results/trees/spike/human_analysis_report.txt)
    + [for *genome* tree](results/trees/genome/human_analysis_report.txt)
  - statistical analysis of mutations on H2H versus non-H2H branches:
    + [for *spike* tree](results/trees/spike/h2h_analysis_report.txt)
    + [for *genome* tree](results/trees/genome/h2h_analysis_report.txt)
  - distribution of mutation effects (as measured in pseudovirus deep mutational scanning) for human versus non-human branches:
    + [for *spike* tree](results/trees/spike/human_effect_dist.svg)
    + [for *genome* tree](results/trees/genome/human_effect_dist.svg)
  - distribution of mutation effects (as measured in pseudovirus deep mutational scanning) for H2H versus non-H2H branches:
    + [for *spike* tree](results/trees/spike/h2h_effect_dist.svg)
    + [for *genome* tree](results/trees/genome/h2h_effect_dist.svg)

Note that all of these plots and analyses refer to the **number of mutation occurrences on branches**, not the final mutation counts in the alignment. So a mutation on a branch that leads to multiple tip nodes counts just once, while a mutation that occurs independently on two branches counts twice. This is the correct way to do statistics on a phylogenetic tree: count mutation occurrences, not alignment counts (eg, see [Bloom and Neher (2023)](https://academic.oup.com/ve/article/9/2/vead055/7265011)).

A nucleotide site can lie in two overlapping CDSs (in MERS-CoV, N / ORF8b, ORF4a / ORF4b, and the orf1b / S boundary). Such a mutation is counted once, as amino-acid changing if it changes the protein in either CDS (attributed to the first CDS in which it does so), and as synonymous only if it is synonymous in both.

### Supplementary robustness analyses of the mutation counts
Because mutations are counted as occurrences on branches, the counts depend on the tree they are counted on. MERS-CoV genomes recombine, so no single phylogeny is correct for every part of the genome, and the comparison of spike to the other genes could in principle be an artifact of the whole-genome topology.

To test this, two extra trees (*genome-topo-S* and *genome-topo-noS*) are built that count mutations over **exactly the same alignment** as the *genome* tree and differ from it only in which sites were used to infer the topology. The `topology_mask_bed` setting of a tree masks extra sites for the tree inference only, while `refine`, `ancestral` and `translate` keep using the full alignment, so the mutation data are held fixed while the tree varies. These trees also set `keep_polytomies`, because the polytomies left by the tree search are exactly the groupings their restricted alignment cannot resolve; resolving those in `augur refine` would use the very sites the topology is meant to exclude.

*genome-topo-noS* is the strongest test: its topology uses no spike sequence whatsoever, so if the spike result were an artifact of where spike sequences place taxa in the whole-genome tree, it should not survive there.

A second, independent check asks whether recombination could be generating the result rather than merely moving it between trees. Transferring a block of sequence between lineages makes that block's mutations appear in more than one place on a single tree, so *recurrence* is the signature recombination leaves. The mutations are therefore split into those occurring exactly once in the tree and those occurring more than once, and the whole comparison is recomputed within each half: if recombination were generating the spike contrast, the contrast would be carried by the recurring mutations. The unsplit totals are reconciled against the published counts of step 18, so these numbers cannot drift away from the paper's.

That recombination occurs in MERS-CoV is established in the literature and is not re-derived here; in particular, a Bayesian model comparison across the best-supported breakpoint found that a single shared tree fits MERS-CoV better than separate trees for the two fragments ([Dudas and Rambaut, 2016](https://doi.org/10.1093/ve/vev023)).

The results are in:
 - [results/figures/supplementary_analyses_human.svg](results/figures/supplementary_analyses_human.svg) and [supplementary_analyses_h2h.svg](results/figures/supplementary_analyses_h2h.svg): panel **a** repeats the spike versus non-spike mutation counts for each topology, one sub-table per tree; panel **b** repeats them split by whether a mutation recurs in the tree. Panel b is drawn only for the human classification, because the H2H homoplastic subset has too few spike mutations to be informative.
 - [results/trees/*/human_homoplasy_report.txt](results/trees): the same homoplasy split as a readable table — recurrence counts, the composition of each half, and the spike, non-spike and interaction statistics within each. Written for the *genome* tree and for the *spike* tree, which confirms the result on an independent taxon set.
 - [results/topology_sensitivity/topology_distances.tsv](results/topology_sensitivity/topology_distances.tsv): confirms the trees really do count the same alignment, and measures how far apart their topologies are. Panel a means nothing unless the topologies genuinely differ, so the figure refuses to draw unless this table covers every tree it shows.

The figures carry no explanatory text of their own, because their legends are written in the paper. Every number such a legend needs is printed to `results/logs/plot_supplementary_figure_{human,h2h}.txt` under "numbers for the figure legend".

## Input data and configuration

The configuration for the analysis is in [config.yaml](config.yaml).

That configuration points to some input data, which are in [./data/](data):

 - [data/reference](data/reference): reference sequences for genome and spike CDS, used for alignments and site numbering.
 - [data/mutation_effects](data/mutation_effects): effects of mutations from experimental measurements; used under additive model to predict spike phenotypes on the tree. Taken from [https://github.com/dms-vep/MERS-Spike-EMC2012-DMS](https://github.com/dms-vep/MERS-Spike-EMC2012-DMS).
 - [data/auspice_config](data/auspice_config): configuration for JSONs for auspice trees.
 - [data/mask](data/mask): regions masked from alignments in tree building. [genome_mask.bed](data/mask/genome_mask.bed) masks the 5' UTR and everything past the end of ORF8b from the genome alignments. [spike_mask.bed](data/mask/spike_mask.bed) and [non_spike_mask.bed](data/mask/non_spike_mask.bed) are `topology_mask_bed` files that mask spike, or everything except spike, when inferring the topology of the two control trees (see [Supplementary robustness analyses](#supplementary-robustness-analyses-of-the-mutation-counts)); they do not affect which mutations are counted.
 - [data/accession_annotations/](data/accession_annotations/): additional annotations for specific accessions:
   + [data/accession_annotations/outbreak_accessions.tsv](data/accession_annotations/outbreak_accessions.tsv): annotates accessions that are part of the 2014 Jeddah outbreak or 2015 South Korea outbreak (or direct exports from these outbreaks to other locations).
   + [data/accession_annotations/experimental_validation_accessions.tsv](data/accession_annotations/experimental_validation_accessions.tsv): annotates accessions chosen for experimental validations with the group they belong to (such as an outbreak) and their host (human or camel).
   + [data/accession_annotations/multi_subject_accessions.tsv](data/accession_annotations/multi_subject_accessions.tsv): file specifying when there are multiple accessions for a single subject (human or camel) that picks one representative one and marks the others as duplicates. This was assembled manually using rationale in the *notes* column.
   + [data/accession_annotations/host_overrides.tsv](data/accession_annotations/host_overrides.tsv): curated host (human or camel) for accessions whose NCBI record has no host annotation, with the supporting reference in the *notes* column. The workflow requires every sequence to have a human or camel host, so a new accession lacking a host needs a row here.
 - [data/experimental_data](data/experimental_data): tidy CSV of neutralization-assay measurements (anti-RBD sera, cDPP4, hDPP4) for the spikes of the strains chosen for experimental validation; neutralization curves are fit to these data (see [Results](#results)). [hDPP4_cell_surface_binding.csv](data/experimental_data/hDPP4_cell_surface_binding.csv) has measurements of the binding of hDPP4 to the spikes of three of these strains on the cell surface as a function of hDPP4 concentration; binding curves are fit to these data.

## Results
All results are placed in `./results`; most results are not tracked in this repo.

The final tree JSONs, which can be visualized by uploading to [https://auspice.us/](https://auspice.us/), are placed in [./auspice/](auspice).

Other tracked results:
 - [./results/figures/](results/figures): SVGs of the paper figure, [tree_human.svg](results/figures/tree_human.svg) and [tree_h2h.svg](results/figures/tree_h2h.svg). Each shows the *spike* tree with zoomed views of the two outbreaks (panel a), a table of the spike mutation counts on human versus non-human branches or on H2H versus non-H2H branches of that tree (panel b), the same counts for spike versus the other genes on the *genome* tree (panel c), and the distributions of the measured effects of the spike mutations of each branch class (panel d). The human figure also has a summary of the neutralization IC50s of the strains of the outbreaks (panel e) and the curves of hDPP4 binding to the spikes of some of these strains on the cell surface (panel f); these experimental data are the same for both figures, so they are shown only once.
 - [./results/figures/](results/figures): SVGs of the supplementary robustness figure, [supplementary_analyses_human.svg](results/figures/supplementary_analyses_human.svg) and [supplementary_analyses_h2h.svg](results/figures/supplementary_analyses_h2h.svg). Each repeats the spike versus non-spike mutation counts of panel c of the paper figure under a perturbation: across three topologies that count the same alignment and differ only in the tree (panel a), and split by whether a mutation recurs in the tree (panel b, human only) (see [Supplementary robustness analyses](#supplementary-robustness-analyses-of-the-mutation-counts)).
 - [./results/topology_sensitivity/](results/topology_sensitivity): [topology_distances.tsv](results/topology_sensitivity/topology_distances.tsv) records that the trees of panel a count identical alignments, and how many bipartitions their topologies share.
 - [./results/neutralization_curves/](results/neutralization_curves): fits of neutralization curves (using [neutcurve](https://jbloomlab.github.io/neutcurve/)) to the experimental neutralization data. [ic50s.csv](results/neutralization_curves/ic50s.csv) has the IC50s, and [neutralization_curves.svg](results/neutralization_curves/neutralization_curves.svg) plots the curves of the strains of each outbreak for each assay.
 - [./results/binding_curves/](results/binding_curves): [binding_fits.csv](results/binding_curves/binding_fits.csv) has the fits (using [neutcurve](https://jbloomlab.github.io/neutcurve/)) to the curves of the binding of hDPP4 to spikes on the cell surface; the curves are plotted in the figures in [./results/figures/](results/figures).

## Running the workflow
Create the conda environment in [environment.yml](environment.yml).
The aligner, tree builder and timetree program (`mafft`, `iqtree`, `treetime`) are pinned to exact versions there, because the inferred trees depend on them: a different `iqtree` version gives a different (and less clock-like) spike tree.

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
3. **Parse and organize** – keep full-length genomes (`min_genome_length`), extract the S CDS (keeping those at least `min_spike_length`), drop sequences with more than `max_ambiguous_frac` ambiguous nucleotides, clean metadata, and generate a summary report.
4. **Filter sequences** – remove lab-passaged sequences and those without collection dates.
5. **Remove multi-accessions** *(conditional)* – when `remove_multi_accessions` is set for a tree, remove duplicate accessions from the same subject, keeping the representative accession (or the first available alternative).
6. **Align** – align sequences with `augur align` against GenBank reference.
7. **Divergence filter** – remove sequences with excessive divergence from the reference.
8. **Simplify host** – simplify host metadata (e.g., "Homo sapiens" to "human", "Camelus" to "camel"), apply the curated host overrides, and require every sequence to be human or camel.
9. **Add country** – derive a `country` column from `location` by splitting at `:` and taking the leading value.
10. **Annotate accessions** *(conditional)* – add per-accession annotations (e.g., outbreak labels) from external TSVs configured in `accession_annotations`; writes a summary of matched/unmatched accessions. Skipped when `accession_annotations` is null/empty.
11. **Mask** *(conditional)* – mask the alignment regions in the BED file (for the genome trees, the 5' UTR and everything past the end of ORF8b, so the poorly sequenced 3' end). Skipped when `mask_bed` is null.
12. **Topology mask** *(conditional)* – mask further regions for inferring the topology only, leaving the alignment the mutations are counted over untouched. Only run for trees that set `topology_mask_bed`.
13. **Tree** – infer maximum-likelihood tree with `augur tree` (IQ-TREE), from the topology-masked alignment where there is one.
14. **Refine** – build timetree with `augur refine`, passing `--keep-polytomies` for trees that set `keep_polytomies`.
15. **Ancestral** – infer ancestral nucleotide sequences with `augur ancestral`.
16. **Translate** – translate nucleotide mutations to amino acid mutations with `augur translate`.
17. **Classify H2H branches** - classify branches as H2H or non-H2H depending on if they represent likely human to human transmission, and catalog mutations on each type of branch.
18. **Classify human branches** - classify branches as human or non-human depending on whether they lead to human tip nodes or to clades in which all tips are human, and catalog mutations on each type of branch.
19. **Analyze mutations on branch types** - analyze differences in counts and effects of mutations on human vs non-human or H2H versus non-H2H branches.
20. **Score mutation effects** – compute the cumulative spike amino acid mutations of each node relative to the reference strain and score each phenotype (cDPP4 binding, anti-RBD sera escape) as additive sums of per-mutation effects.
21. **Generate phenotype auspice config** – create auspice color scale configuration for phenotype scores.
22. **Generate annotation auspice config** – create auspice categorical coloring configuration for accession annotations, and pin the `host` color scale to `figure.tip_colors` so the Auspice trees color human and camel the same way the paper figures do.
23. **Export** – export Auspice JSON with `augur export v2`, including phenotype and annotation colorings.
24. **Experimental validation spikes** – translate spike CDS sequences for selected strains to protein, compute mutations relative to a reference accession, and write a TSV with protein sequences and mutation annotations.
25. **Plot tree figures** – draw the reproducible SVG figures (see [Results](#results)) from the exported Auspice JSON using `baltic`, with tables of mutation counts taken from the mutation analyses (step 18).
26. **Topology distances** – check that the trees of the supplementary figure count mutations over identical alignments, and measure how many bipartitions their topologies share (see [Results](#results)).
27. **Homoplasy statistics** – split the mutations by whether they recur in the tree, recompute the spike versus non-spike comparison within each half, write a report (see [Results](#results)), and reconcile the unsplit totals against step 18.
28. **Plot supplementary figure** – draw the SVG figures repeating the spike versus non-spike mutation counts across those topologies and across the homoplasy split (see [Results](#results)).
29. **Fit neutralization curves** – fit curves to the neutralization data with `neutcurve`, write the IC50s, and plot the curves of each assay (see [Results](#results)).
30. **Fit binding curves** – fit curves with `neutcurve` to the binding of hDPP4 to spikes on the cell surface, checking that the strains in the data match the strains for experimental validation (see [Results](#results)).
