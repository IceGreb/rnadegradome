process SRNA_SHUFFLE {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("${prefix}*.shuffled.fa"), emit: fasta
    tuple val(meta), path("${prefix}.srna-shuffle.stats.json"), emit: stats
    tuple val("${task.process}"), val('degrseq'), eval('degrseq --version'), emit: versions_degrseq, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    degrseq srna-shuffle \\
        --fasta ${fasta} \\
        --prefix ${prefix} \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    # one record: an empty FASTA gives no chunks downstream and CLEAVAGE_STATS would never run
    printf '>stub_shuffled_1\nUGACAGAAGAGAGUGAGCAC\n' > ${prefix}.shuffled.fa
    touch ${prefix}.srna-shuffle.stats.json
    """
}
