// Dominant isoform per gene from the group's 5P sums (DL-088-DL-090; spec package_build/18_11_2026_dominant-isoforms_spec.md).
// in:  [ meta, 5P sum plus, 5P sum minus ] (CAP_CLASS sums); [ meta2, transcript table with @covlen,@cdslen ] (PREPARE_GENOME)
// out: list [ meta, <prefix>.dominant_isoforms.tsv ] (CAP_MASK); stats (default mode)
process DOMINANT_ISOFORMS {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(plus), path(minus)
    tuple val(meta2), path(table)

    output:
    tuple val(meta), path("*.dominant_isoforms.tsv"), emit: list
    tuple val(meta), path("*.dominant_isoforms.stats.tsv"), emit: stats, optional: true
    tuple val("${task.process}"), val('bedtools'), eval('bedtools --version | sed "s/bedtools v//"'), emit: versions_bedtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def compat = args.contains('--nanopare_compat') ? 1 : 0
    """
    dominant_isoforms.sh ${table} ${plus} ${minus} ${prefix} ${compat}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.dominant_isoforms.tsv ${prefix}.dominant_isoforms.stats.tsv
    """
}
