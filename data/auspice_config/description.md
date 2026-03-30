## Overview
Phylogenetic tree of MERS-CoV sequences that can be colored by spike phenotypes.

The sequences can be colored by spike phenotypes as calculated as the additive sum of experimental measurements of the effects of mutations to the EMC2012 strain.
Use the *Color By* dropdown to color by the total effect of all mutations on each phenotype, the effect of max magnitude effect mutation, or the identity of the max magnitude effect mutation.
Sequences can also be colored by host species, geographic region, collection date, or amino-acid genotype using the *Color By* dropdown, and you can click on individual sequences for more details.

You can also use the *outbreak* column to identify which sequences are from the 2014 Jeddah outbreak or 2015 South Korea outbreak.

The tree is built using sequences from Genbank, excluding lab-passaged sequences and sequences without collection dates.
See [https://github.com/jbloomlab/MERS-tree](https://github.com/jbloomlab/MERS-tree) for the code used to build the tree; as described on that page there are the following versions of the tree:

  - *genome-all*: tree of all full-genome sequences
  - *spike-all*: tree of all spike CDS sequences
  - *genome-unique*: tree of full-genome sequences after trying to keep just one accession for each unique subject (human or camel) when there are multiple sequences from the same subject.
  - *spike-unique*: tree of spike CDS sequences after trying to keep just one accession for each unique subject (human or camel) when there are multiple sequences from the same subject.
