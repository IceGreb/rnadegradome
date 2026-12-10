// Dominant isoform per gene from the group's 5P sums (DL-088-DL-090; spec package_build/18_11_2026_dominant-isoforms_spec.md).
// in:  [ meta, 5P sum plus, 5P sum minus ] (CAP_CLASS sums); [ meta2, transcript table with @covlen,@cdslen ] (PREPARE_GENOME)
// out: list [ meta, <prefix>.dominant_isoforms.tsv ] (CAP_MASK); stats (default mode)
process DOMINANT_ISOFORMS {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/28/28d8f70fe5c80f4ee3ab8c5ae8eba64272c2876a992565af762eda435b1ef0c7/data'
        : 'community.wave.seqera.io/library/bedtools_coreutils_gawk:6ed646904196a3ec'}"

    input:
    tuple val(meta), path(plus), path(minus)
    tuple val(meta2), path(table)

    output:
    tuple val(meta), path("${prefix}.dominant_isoforms.tsv"), emit: list
    tuple val(meta), path("${prefix}.dominant_isoforms.stats.tsv"), emit: stats, optional: true
    tuple val("${task.process}"), val('bedtools'), eval('bedtools --version | sed "s/bedtools v//"'), emit: versions_bedtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    """
    dominant_isoforms.sh ${table} ${plus} ${minus} ${prefix} ${args}
    """

    stub:
    def args  = task.ext.args ?: ''
    prefix    = task.ext.prefix ?: "${meta.id}"
    def stats = args.contains('--nanopare_compat') ? '' : "touch ${prefix}.dominant_isoforms.stats.tsv"
    """
    touch ${prefix}.dominant_isoforms.tsv
    ${stats}
    """
}
