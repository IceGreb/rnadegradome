process END_COUNTS {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(bam)
    tuple val(meta2), path(fasta), path(fai)

    output:
    tuple val(meta), path("*.ends.plus.bedgraph"), path("*.ends.minus.bedgraph"), emit: ends
    tuple val(meta), path("*.cap.plus.bedgraph"), path("*.cap.minus.bedgraph"), emit: cap, optional: true
    tuple val(meta), path("*.cov*.bedgraph"), emit: coverage, optional: true
    tuple val(meta), path("*.end-counts.stats.json"), emit: stats
    tuple val("${task.process}"), val('degrseq'), eval('degrseq --version'), emit: versions_degrseq, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    degrseq end-counts \\
        --bam ${bam} \\
        --fasta ${fasta} \\
        --library ${meta.library} \\
        --prefix ${prefix} \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def cap    = meta.library == '5P' ? "touch ${prefix}.cap.plus.bedgraph ${prefix}.cap.minus.bedgraph" : ''
    """
    touch ${prefix}.ends.plus.bedgraph ${prefix}.ends.minus.bedgraph ${prefix}.end-counts.stats.json
    ${cap}
    """
}
