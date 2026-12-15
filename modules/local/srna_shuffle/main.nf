process SRNA_SHUFFLE {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d3/d306966cf2e617fb3892353b5d48e51c0b20fe3220158524e128df1fc57632c4/data'
        : 'community.wave.seqera.io/library/degrseq:0.1.0--58ec54e1dc9aab9c'}"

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
