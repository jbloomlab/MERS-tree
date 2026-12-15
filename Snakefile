"""Snakemake workflow for MERS-CoV phylogenetic tree inference."""

import shlex


configfile: "config.yaml"


def counting_alignment(wc):
    """Alignment the mutations are counted over (`refine` and `ancestral`).

    This is every site left by the tree's `mask_bed`, and it does not depend on
    `topology_mask_bed`: trees that restrict the sites used to infer the topology still
    count mutations over the full alignment, so the mutation data are held fixed while
    the topology varies.
    """
    if config["trees"][wc.tree]["mask_bed"]:
        return f"results/trees/{wc.tree}/alignment_masked.fasta"
    return f"results/trees/{wc.tree}/alignment_divfiltered.fasta"


def topology_alignment(wc):
    """Alignment the topology is inferred from (`tree`).

    Equal to `counting_alignment` unless the tree sets `topology_mask_bed`, which masks
    additional sites for the tree inference only.
    """
    if config["trees"][wc.tree]["topology_mask_bed"]:
        return f"results/trees/{wc.tree}/alignment_topology.fasta"
    return counting_alignment(wc)


rule all:
    input:
        expand(
            f"auspice/{config['auspice_prefix']}_{{tree}}.json",
            tree=config["trees"],
        ),
        config["experimental_validation_spikes"]["output_tsv"],
        expand(
            "results/trees/{tree}/{branch_type}_mutation_list.tsv",
            tree=config["trees"],
            branch_type=["human", "h2h"],
        ),
        expand(
            "results/trees/{tree}/{branch_type}_analysis_report.txt",
            tree=config["trees"],
            branch_type=["human", "h2h"],
        ),
        expand(
            "results/trees/{tree}/{branch_type}_effect_dist.svg",
            tree=config["trees"],
            branch_type=["human", "h2h"],
        ),
        expand(
            "results/figures/tree_{branch_type}.svg",
            branch_type=list(config["figure"]["branch_classes"]),
        ),
        expand(
            "results/figures/supplementary_analyses_{branch_type}.svg",
            branch_type=list(config["figure"]["branch_classes"]),
        ),
        "results/neutralization_curves/ic50s.csv",
        config["neutcurve"]["output_svg"],


rule download_mers_sequences:
    """Download all MERS-CoV sequences from NCBI using datasets CLI."""
    output:
        zipfile="results/sequences/raw/mers_dataset.zip",
    conda:
        "environment.yml"
    log:
        "results/logs/download_mers_sequences.txt",
    params:
        taxon_id=config["mers_taxon_id"],
    shell:
        """
        datasets download virus genome taxon {params.taxon_id} \
            --include genome,cds,biosample \
            --filename {output.zipfile} \
            &> {log}
        """


rule extract_raw_data:
    """Unzip dataset and extract metadata TSV."""
    input:
        zipfile="results/sequences/raw/mers_dataset.zip",
    output:
        genomes="results/sequences/raw/genomes.fasta",
        cds="results/sequences/raw/cds.fasta",
        metadata="results/sequences/raw/metadata.tsv",
    conda:
        "environment.yml"
    log:
        "results/logs/extract_raw_data.txt",
    params:
        raw_dir="results/sequences/raw",
    shell:
        """
        (
        # Unzip the dataset
        unzip -o {input.zipfile} -d {params.raw_dir}/unzipped

        # Copy genome FASTA
        cp {params.raw_dir}/unzipped/ncbi_dataset/data/genomic.fna {output.genomes}

        # Copy CDS FASTA
        cp {params.raw_dir}/unzipped/ncbi_dataset/data/cds.fna {output.cds}

        # Extract metadata to TSV
        dataformat tsv virus-genome \
            --inputfile {params.raw_dir}/unzipped/ncbi_dataset/data/data_report.jsonl \
            --fields accession,virus-name,isolate-lineage,isolate-collection-date,geo-location,geo-region,host-name,host-common-name,is-lab-host,lab-host,length,completeness,release-date,biosample-acc,sourcedb \
            > {output.metadata}
        ) &> {log}
        """


rule parse_and_organize:
    """Parse raw downloads into organized genome, S CDS, and metadata files."""
    input:
        genomes="results/sequences/raw/genomes.fasta",
        cds="results/sequences/raw/cds.fasta",
        metadata="results/sequences/raw/metadata.tsv",
    output:
        genomes="results/sequences/genomes.fasta",
        s_cds="results/sequences/spike_cds.fasta",
        metadata="results/sequences/metadata.tsv",
        summary="results/sequences/download_summary.txt",
    conda:
        "environment.yml"
    log:
        "results/logs/parse_and_organize.txt",
    params:
        min_length=config["min_genome_length"],
        min_spike_length=config["min_spike_length"],
        max_ambiguous_frac=config["max_ambiguous_frac"],
    script:
        "scripts/parse_sequences.py"


rule filter_sequences:
    """Filter sequences: remove lab-passaged and those without collection dates."""
    input:
        sequences=lambda wc: config["trees"][wc.tree]["sequences"],
        metadata="results/sequences/metadata.tsv",
    output:
        sequences="results/trees/{tree}/sequences_filtered.fasta",
        metadata="results/trees/{tree}/metadata_filtered.tsv",
    conda:
        "environment.yml"
    log:
        "results/logs/filter_sequences_{tree}.txt",
    script:
        "scripts/filter_sequences.py"


rule remove_multi_accessions:
    """Remove duplicate accessions when multiple sequences come from one subject."""
    input:
        sequences=rules.filter_sequences.output.sequences,
        metadata=rules.filter_sequences.output.metadata,
        multi_accessions_tsv=lambda wc: config["trees"][wc.tree][
            "remove_multi_accessions"
        ],
    output:
        sequences="results/trees/{tree}/sequences_multi_filtered.fasta",
        metadata="results/trees/{tree}/metadata_multi_filtered.tsv",
    conda:
        "environment.yml"
    log:
        "results/logs/remove_multi_accessions_{tree}.txt",
    script:
        "scripts/remove_multi_accessions.py"


rule align:
    """Align sequences using augur align."""
    input:
        sequences=lambda wc: (
            f"results/trees/{wc.tree}/sequences_multi_filtered.fasta"
            if config["trees"][wc.tree]["remove_multi_accessions"]
            else f"results/trees/{wc.tree}/sequences_filtered.fasta"
        ),
        reference_sequence=lambda wc: config["trees"][wc.tree]["reference_gb"],
    output:
        alignment="results/trees/{tree}/alignment.fasta",
    threads: 4
    conda:
        "environment.yml"
    log:
        "results/logs/align_{tree}.txt",
    shell:
        """
        augur align \
            --sequences {input.sequences} \
            --output {output.alignment} \
            --nthreads {threads} \
            --reference-sequence {input.reference_sequence} \
            --remove-reference \
            --fill-gaps \
            &> {log}
        """


rule divergence_filter:
    """Filter sequences by divergence from reference."""
    input:
        alignment=rules.align.output.alignment,
        metadata=lambda wc: (
            f"results/trees/{wc.tree}/metadata_multi_filtered.tsv"
            if config["trees"][wc.tree]["remove_multi_accessions"]
            else f"results/trees/{wc.tree}/metadata_filtered.tsv"
        ),
        reference_gb=lambda wc: config["trees"][wc.tree]["reference_gb"],
    output:
        alignment="results/trees/{tree}/alignment_divfiltered.fasta",
        metadata="results/trees/{tree}/metadata_divfiltered.tsv",
    conda:
        "environment.yml"
    log:
        "results/logs/divergence_filter_{tree}.txt",
    params:
        max_reference_divergence=lambda wc: config["trees"][wc.tree][
            "max_reference_divergence"
        ],
    script:
        "scripts/divergence_filter.py"


rule simplify_host:
    """Simplify host metadata ('Homo sapiens' -> 'human', 'Camelus*' -> 'camel'), apply curated host overrides, and require every host to be human or camel."""
    input:
        metadata=rules.divergence_filter.output.metadata,
        host_overrides=[config["host_overrides"]] if config["host_overrides"] else [],
    output:
        metadata="results/trees/{tree}/metadata_host_simplified.tsv",
    conda:
        "environment.yml"
    log:
        "results/logs/simplify_host_{tree}.txt",
    script:
        "scripts/simplify_host.py"


rule add_country:
    """Add country column derived from location (split at colon)."""
    input:
        metadata=rules.simplify_host.output.metadata,
    output:
        metadata="results/trees/{tree}/metadata_with_country.tsv",
    conda:
        "environment.yml"
    log:
        "results/logs/add_country_{tree}.txt",
    script:
        "scripts/add_country.py"


rule annotate_accessions:
    """Add per-accession annotations (e.g., outbreak) to metadata from external TSVs."""
    input:
        metadata=rules.add_country.output.metadata,
        annotation_tsvs=[
            v["tsv"] for v in (config["accession_annotations"] or {}).values()
        ],
    output:
        metadata="results/trees/{tree}/metadata_annotated.tsv",
        summary="results/trees/{tree}/annotation_accessions_summary.txt",
    conda:
        "environment.yml"
    log:
        "results/logs/annotate_accessions_{tree}.txt",
    params:
        annotations_config=config["accession_annotations"] or {},
    script:
        "scripts/annotate_accessions.py"


rule mask:
    """Mask sites in alignment (e.g., UTRs)."""
    input:
        alignment=rules.divergence_filter.output.alignment,
        mask_bed=lambda wc: config["trees"][wc.tree]["mask_bed"],
    output:
        alignment="results/trees/{tree}/alignment_masked.fasta",
    conda:
        "environment.yml"
    log:
        "results/logs/mask_{tree}.txt",
    shell:
        """
        augur mask \
            --sequences {input.alignment} \
            --mask {input.mask_bed} \
            --output {output.alignment} \
            &> {log}
        """


rule topology_mask:
    """Mask sites used only to infer the topology, not to count mutations.

    Only built for trees that set `topology_mask_bed`; `rule tree` then infers the topology
    from this alignment while `refine` and `ancestral` keep using the full one, so the tree
    changes but the mutations counted on it do not.
    """
    input:
        alignment=counting_alignment,
        mask_bed=lambda wc: config["trees"][wc.tree]["topology_mask_bed"],
    output:
        alignment="results/trees/{tree}/alignment_topology.fasta",
    conda:
        "environment.yml"
    log:
        "results/logs/topology_mask_{tree}.txt",
    shell:
        """
        augur mask \
            --sequences {input.alignment} \
            --mask {input.mask_bed} \
            --output {output.alignment} \
            &> {log}
        """


rule tree:
    """Infer tree using augur tree."""
    input:
        alignment=topology_alignment,
    output:
        tree="results/trees/{tree}/tree_raw.nwk",
    # IQ-TREE topology depends on the thread count even with a fixed seed, so pin
    # to one thread to get identical trees regardless of the snakemake -j value.
    threads: 1
    conda:
        "environment.yml"
    log:
        "results/logs/tree_{tree}.txt",
    params:
        # complete IQ-TREE arguments for this tree (search effort and seed), from the
        # config; --override-default-args makes them replace augur's shallow defaults
        iqtree_args=lambda wc: shlex.quote(config["trees"][wc.tree]["iqtree_args"]),
    shell:
        """
        augur tree \
            --alignment {input.alignment} \
            --output {output.tree} \
            --nthreads {threads} \
            --override-default-args \
            --tree-builder-args={params.iqtree_args} \
            &> {log}
        """


rule refine:
    """Refine the tree using augur refine."""
    input:
        tree=rules.tree.output.tree,
        alignment=counting_alignment,
        metadata=rules.simplify_host.output.metadata,
    output:
        tree="results/trees/{tree}/tree.nwk",
        node_data="results/trees/{tree}/branch_lengths.json",
    conda:
        "environment.yml"
    log:
        "results/logs/refine_{tree}.txt",
    params:
        strain_id="accession",
        # for a tree whose topology comes from only part of the alignment, the polytomies
        # left by the tree search are the groupings that those sites cannot resolve;
        # resolving them here would use the very sites the topology excludes
        keep_polytomies=lambda wc: (
            "--keep-polytomies" if config["trees"][wc.tree]["keep_polytomies"] else ""
        ),
    shell:
        """
        augur refine \
            --tree {input.tree} \
            --alignment {input.alignment} \
            --metadata {input.metadata} \
            --metadata-id-columns {params.strain_id} \
            --output-tree {output.tree} \
            --output-node-data {output.node_data} \
            --timetree \
            --use-fft \
            --coalescent opt \
            --seed 1 \
            {params.keep_polytomies} \
            &> {log}
        """


rule ancestral:
    """Infer ancestral nucleotide sequences."""
    input:
        tree=rules.refine.output.tree,
        alignment=counting_alignment,
        root_sequence=lambda wc: config["trees"][wc.tree]["reference_gb"],
    output:
        node_data="results/trees/{tree}/nt_muts.json",
    conda:
        "environment.yml"
    log:
        "results/logs/ancestral_{tree}.txt",
    shell:
        """
        augur ancestral \
            --tree {input.tree} \
            --alignment {input.alignment} \
            --root-sequence {input.root_sequence} \
            --output-node-data {output.node_data} \
            --seed 1 \
            &> {log}
        """


rule translate:
    """Translate nucleotide mutations to amino acid mutations."""
    input:
        tree=rules.refine.output.tree,
        node_data=rules.ancestral.output.node_data,
        reference_sequence=lambda wc: config["trees"][wc.tree]["reference_gb"],
    output:
        node_data="results/trees/{tree}/aa_muts.json",
    conda:
        "environment.yml"
    log:
        "results/logs/translate_{tree}.txt",
    shell:
        """
        augur translate \
            --tree {input.tree} \
            --ancestral-sequences {input.node_data} \
            --reference-sequence {input.reference_sequence} \
            --output-node-data {output.node_data} \
            &> {log}
        """


rule score_mutation_effects:
    """Score tree nodes based on per-mutation spike phenotype effects."""
    input:
        tree=rules.refine.output.tree,
        aa_muts=rules.translate.output.node_data,
        mutation_effects=config["spike_mutation_effects"],
    output:
        node_data="results/trees/{tree}/mutation_effects_scores.json",
    conda:
        "environment.yml"
    log:
        "results/logs/score_mutation_effects_{tree}.txt",
    params:
        spike_gene_name=config["spike_gene_name"],
        phenotypes=list(config["spike_phenotypes"].keys()),
        phenotype_names=list(config["spike_phenotypes"].values()),
    shell:
        """
        python scripts/score_mutation_effects.py \
            --tree-newick {input.tree} \
            --aa-muts {input.aa_muts} \
            --mutation-effects {input.mutation_effects} \
            --spike-gene-name {params.spike_gene_name} \
            --phenotypes {params.phenotypes:q} \
            --phenotype-names {params.phenotype_names:q} \
            --output {output.node_data} \
            &> {log}
        """


rule generate_phenotype_auspice_config:
    """Generate auspice config with color scales for phenotype scores."""
    input:
        node_data=rules.score_mutation_effects.output.node_data,
    output:
        auspice_config="results/trees/{tree}/auspice_config_phenotypes.json",
    conda:
        "environment.yml"
    log:
        "results/logs/generate_phenotype_auspice_config_{tree}.txt",
    params:
        phenotype_names=list(config["spike_phenotypes"].values()),
        continuous_scale=config["phenotype_color_scale"],
    shell:
        """
        python scripts/generate_phenotype_auspice_config.py \
            --phenotypes {params.phenotype_names:q} \
            --continuous-scale {params.continuous_scale:q} \
            --node-data {input.node_data} \
            --output {output.auspice_config} \
            &> {log}
        """


rule generate_annotation_auspice_config:
    """Generate auspice config with categorical colorings for accession annotations."""
    output:
        auspice_config="results/trees/{tree}/auspice_config_annotations.json",
    conda:
        "environment.yml"
    log:
        "results/logs/generate_annotation_auspice_config_{tree}.txt",
    params:
        annotation_names=[
            v["annotation_name"]
            for v in (config["accession_annotations"] or {}).values()
        ],
        # the figures and the Auspice trees must color hosts the same way
        host_colors=config["figure"]["tip_colors"],
    script:
        "scripts/generate_annotation_auspice_config.py"


rule classify_h2h_branches:
    """Classify human-to-human transmission branches."""
    input:
        tree=rules.refine.output.tree,
        branch_lengths=rules.refine.output.node_data,
        nt_muts=rules.ancestral.output.node_data,
        aa_muts=rules.translate.output.node_data,
        metadata=lambda wc: (
            f"results/trees/{wc.tree}/metadata_annotated.tsv"
            if config["accession_annotations"]
            else f"results/trees/{wc.tree}/metadata_with_country.tsv"
        ),
    output:
        h2h_branches="results/trees/{tree}/h2h_branches.json",
        h2h_mutation_list="results/trees/{tree}/h2h_mutation_list.tsv",
    log:
        "results/logs/classify_h2h_branches_{tree}.txt",
    conda:
        "environment.yml"
    params:
        **config["h2h_params"],
    script:
        "scripts/classify_h2h_branches.py"


rule classify_human_branches:
    """Classify branches leading only to human tips as human."""
    input:
        tree=rules.refine.output.tree,
        nt_muts=rules.ancestral.output.node_data,
        aa_muts=rules.translate.output.node_data,
        metadata=lambda wc: (
            f"results/trees/{wc.tree}/metadata_annotated.tsv"
            if config["accession_annotations"]
            else f"results/trees/{wc.tree}/metadata_with_country.tsv"
        ),
    output:
        human_branches="results/trees/{tree}/human_branches.json",
        human_mutation_list="results/trees/{tree}/human_mutation_list.tsv",
    log:
        "results/logs/classify_human_branches_{tree}.txt",
    conda:
        "environment.yml"
    script:
        "scripts/classify_human_branches.py"


rule analyze_mutations:
    """Analyze mutations on different branch types (eg, human or h2h)."""
    input:
        mutation_list="results/trees/{tree}/{branch_type}_mutation_list.tsv",
        tree=rules.refine.output.tree,
        nt_muts=rules.ancestral.output.node_data,
        aa_muts=rules.translate.output.node_data,
        spike_mutation_effects=config["spike_mutation_effects"],
    output:
        report="results/trees/{tree}/{branch_type}_analysis_report.txt",
        effect_dist_plot="results/trees/{tree}/{branch_type}_effect_dist.svg",
        stats="results/trees/{tree}/{branch_type}_summary_stats.json",
    log:
        "results/logs/analyze_mutations_{tree}_{branch_type}.txt",
    params:
        spike_phenotypes=config["spike_phenotypes"],
    wildcard_constraints:
        branch_type="h2h|human",
    conda:
        "environment.yml"
    script:
        "scripts/analyze_mutations.py"


rule export:
    """Export auspice JSON for visualization."""
    input:
        tree=rules.refine.output.tree,
        branch_lengths=rules.refine.output.node_data,
        nt_muts=rules.ancestral.output.node_data,
        aa_muts=rules.translate.output.node_data,
        mutation_effects_scores=rules.score_mutation_effects.output.node_data,
        h2h_branches=rules.classify_h2h_branches.output.h2h_branches,
        human_branches=rules.classify_human_branches.output.human_branches,
        metadata=lambda wc: (
            f"results/trees/{wc.tree}/metadata_annotated.tsv"
            if config["accession_annotations"]
            else f"results/trees/{wc.tree}/metadata_with_country.tsv"
        ),
        auspice_config="data/auspice_config/auspice_config.json",
        phenotype_auspice_config=rules.generate_phenotype_auspice_config.output.auspice_config,
        annotation_auspice_config=rules.generate_annotation_auspice_config.output.auspice_config,
        description="data/auspice_config/description.md",
    output:
        auspice_json=f"auspice/{config['auspice_prefix']}_{{tree}}.json",
    conda:
        "environment.yml"
    log:
        "results/logs/export_{tree}.txt",
    params:
        strain_id="accession",
        title=lambda wc: shlex.quote(config["trees"][wc.tree]["title"]),
    shell:
        # PYTHONHASHSEED=0 because augur export orders attributes in the JSON by set
        # iteration, which varies run to run under Python's default hash randomization
        """
        PYTHONHASHSEED=0 augur export v2 \
            --tree {input.tree} \
            --node-data {input.branch_lengths} {input.nt_muts} {input.aa_muts} \
                {input.mutation_effects_scores} {input.h2h_branches} \
                {input.human_branches} \
            --include-root-sequence-inline \
            --metadata {input.metadata} \
            --metadata-id-columns {params.strain_id} \
            --output {output.auspice_json} \
            --title {params.title} \
            --auspice-config {input.auspice_config} \
                {input.annotation_auspice_config} \
                {input.phenotype_auspice_config} \
            --description {input.description} \
            --no-minify-json \
            &> {log}
        """


rule fit_binding_curves:
    """Fit curves with neutcurve to the binding of hDPP4 to spikes on the cell surface."""
    input:
        data=config["binding"]["data"],
        validation_spikes=config["experimental_validation_spikes"]["output_tsv"],
    output:
        fits=config["binding"]["output_fits"],
        points=config["binding"]["output_points"],
    conda:
        "environment.yml"
    log:
        "results/logs/fit_binding_curves.txt",
    params:
        binding=config["binding"],
        neutcurve=config["neutcurve"],
    script:
        "scripts/fit_binding_curves.py"


def if_experimental_panels(path):
    """Input function: `path` if the figure of the branch type draws panels e and f, else no input."""
    return lambda wc: (
        path
        if config["figure"]["branch_classes"][wc.branch_type]["experimental_panels"]
        else []
    )


rule topology_distances:
    """Check the topology-sensitivity trees count the same alignment and measure how far apart their topologies are."""
    input:
        trees=[
            f"results/trees/{p['tree']}/tree.nwk"
            for p in config["supplementary_figure"]["panels"]
        ],
        raw_trees=[
            f"results/trees/{p['tree']}/tree_raw.nwk"
            for p in config["supplementary_figure"]["panels"]
        ],
        alignments=[
            f"results/trees/{p['tree']}/alignment_masked.fasta"
            if config["trees"][p["tree"]]["mask_bed"]
            else f"results/trees/{p['tree']}/alignment_divfiltered.fasta"
            for p in config["supplementary_figure"]["panels"]
        ],
    output:
        tsv=config["supplementary_figure"]["distances_tsv"],
    params:
        tree_names=[p["tree"] for p in config["supplementary_figure"]["panels"]],
    conda:
        "environment.yml"
    log:
        "results/logs/topology_distances.txt",
    script:
        "scripts/topology_distances.py"


rule homoplasy_stats:
    """Split the mutations by whether they recur in the tree and re-run the spike comparison.

    Recurrence is the signature recombination leaves on a single tree, so comparing the two
    halves tests whether recombination could be generating the spike contrast. The unsplit
    totals are reconciled against `analyze_mutations`' own output, so these numbers cannot
    drift away from the published ones.
    """
    input:
        mutation_list="results/trees/{tree}/{branch_type}_mutation_list.tsv",
        tree=rules.refine.output.tree,
        summary_stats="results/trees/{tree}/{branch_type}_summary_stats.json",
    output:
        stats="results/trees/{tree}/{branch_type}_homoplasy_stats.json",
        report="results/trees/{tree}/{branch_type}_homoplasy_report.txt",
    conda:
        "environment.yml"
    log:
        "results/logs/homoplasy_stats_{tree}_{branch_type}.txt",
    wildcard_constraints:
        branch_type="human|h2h",
    script:
        "scripts/homoplasy_stats.py"


rule plot_supplementary_figure:
    """Plot the supplementary robustness analyses: topology sensitivity and homoplasy."""
    input:
        stats=lambda wc: [
            f"results/trees/{p['tree']}/{wc.branch_type}_summary_stats.json"
            for p in config["supplementary_figure"]["panels"]
        ],
        distances=config["supplementary_figure"]["distances_tsv"],
        # panel b is only drawn for some branch classes; for the others these are empty
        homoplasy=lambda wc: (
            [
                f"results/trees/{config['supplementary_figure']['homoplasy_tree']}"
                f"/{wc.branch_type}_homoplasy_stats.json"
            ]
            if wc.branch_type in config["supplementary_figure"]["homoplasy_branch_types"]
            else []
        ),
        homoplasy_footer=lambda wc: (
            [
                f"results/trees/{config['supplementary_figure']['homoplasy_footer_tree']}"
                f"/{wc.branch_type}_homoplasy_stats.json"
            ]
            if wc.branch_type in config["supplementary_figure"]["homoplasy_branch_types"]
            else []
        ),
    output:
        svg="results/figures/supplementary_analyses_{branch_type}.svg",
    params:
        supplementary_figure=config["supplementary_figure"],
        branch_class=lambda wc: config["figure"]["branch_classes"][wc.branch_type],
    conda:
        "environment.yml"
    log:
        "results/logs/plot_supplementary_figure_{branch_type}.txt",
    wildcard_constraints:
        branch_type="human|h2h",
    script:
        "scripts/plot_supplementary_figure.py"


rule plot_tree_figure:
    """Plot the figure: tree with zoomed outbreak clades, tables of mutation counts, and (if the branch class has experimental_panels) neutralization IC50s and binding curves."""
    input:
        auspice_json=(
            f"auspice/{config['auspice_prefix']}_{config['figure']['tree']}.json"
        ),
        label_strains=config["figure"]["label_strains_tsv"],
        spike_stats=lambda wc: (
            f"results/trees/{config['figure']['tree']}/{wc.branch_type}_summary_stats.json"
        ),
        genome_stats=lambda wc: (
            f"results/trees/{config['figure']['genome_tree']}/{wc.branch_type}_summary_stats.json"
        ),
        ic50s=if_experimental_panels("results/neutralization_curves/ic50s.csv"),
        binding_fits=if_experimental_panels(config["binding"]["output_fits"]),
        binding_points=if_experimental_panels(config["binding"]["output_points"]),
    output:
        svg="results/figures/tree_{branch_type}.svg",
    conda:
        "environment.yml"
    log:
        "results/logs/plot_tree_figure_{branch_type}.txt",
    params:
        figure=config["figure"],
        neutcurve=config["neutcurve"],
        binding=config["binding"],
        branch_class=lambda wc: config["figure"]["branch_classes"][wc.branch_type],
        spike_gene_name=config["spike_gene_name"],
    wildcard_constraints:
        branch_type="human|h2h",
    script:
        "scripts/plot_tree_figure.py"


rule experimental_validation_spikes:
    """Extract spike protein sequences and mutations for experimental validation strains."""
    input:
        strains_to_include=config["experimental_validation_spikes"][
            "strains_to_include"
        ],
        spike_cds="results/sequences/spike_cds.fasta",
    output:
        tsv=config["experimental_validation_spikes"]["output_tsv"],
    conda:
        "environment.yml"
    log:
        "results/logs/experimental_validation_spikes.txt",
    params:
        report_muts_from=config["experimental_validation_spikes"]["report_muts_from"],
    script:
        "scripts/experimental_validation_spikes.py"


rule fit_neutralization_curves:
    """Fit neutralization curves with neutcurve: write the IC50s and plot the curves of all assays."""
    input:
        data=config["neutcurve"]["data"],
        validation_spikes=config["experimental_validation_spikes"]["output_tsv"],
    output:
        ic50s="results/neutralization_curves/ic50s.csv",
        svg=config["neutcurve"]["output_svg"],
    conda:
        "environment.yml"
    log:
        "results/logs/fit_neutralization_curves.txt",
    params:
        neutcurve=config["neutcurve"],
    script:
        "scripts/fit_neutralization_curves.py"
