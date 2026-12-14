// Per-gene 5P read counts in capped features and in exons outside them (DL-119, DL-121; endClass.sh l.396-412 under compat).
// in:  [ meta, capped.classified.bed, [ sample names ], [ 5P plus ], [ 5P minus ] ] per condition (CLASSIFY_FEATURES capped, TSO-masked 5P tracks);
//      [ meta2, class.exons_by_gene.bed ] (PREPARE_GENOME); `--nanopare_compat` via ext.args
// out: capped, noncapped [ meta, <prefix>.{capped,noncapped}.counts.tsv ]
process GENE_COUNTS {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/28/28d8f70fe5c80f4ee3ab8c5ae8eba64272c2876a992565af762eda435b1ef0c7/data'
        : 'community.wave.seqera.io/library/bedtools_coreutils_gawk:6ed646904196a3ec'}"

    input:
    tuple val(meta), path(capped), val(names), path(plus, stageAs: 'plus/?/*'), path(minus, stageAs: 'minus/?/*')
    tuple val(meta2), path(exons_by_gene)

    output:
    tuple val(meta), path("${prefix}.capped.counts.tsv"), emit: capped
    tuple val(meta), path("${prefix}.noncapped.counts.tsv"), emit: noncapped
    tuple val("${task.process}"), val('bedtools'), eval('bedtools --version | sed "s/bedtools v//"'), emit: versions_bedtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args    = task.ext.args ?: ''
    prefix      = task.ext.prefix ?: "${meta.id}"
    def tracks  = [ names, plus instanceof List ? plus : [plus], minus instanceof List ? minus : [minus] ].transpose()
        .collect { n, p, m -> "${n} ${p} ${m}" }.join(' ')
    """
    gene_counts.sh ${capped} ${exons_by_gene} ${prefix} ${args} ${tracks}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.capped.counts.tsv ${prefix}.noncapped.counts.tsv
    """
}
