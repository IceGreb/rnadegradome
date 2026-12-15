process SRNA_SHUFFLE {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d3/d306966cf2e617fb3892353b5d48e51c0b20fe3220158524e128df1fc57632c4/data'
        : 'community.wave.seqera.io/library/degrseq:0.1.0--58ec54e1dc9aab9c'}"

    input:
    tuple val(meta), path(fasta)
    val seed // integer, or [] for the tool's default; --seed in ext.args wins

    output:
    tuple val(meta), path("${prefix}.shuffled.fa"), emit: fasta, optional: true // --layout combined (default)
    tuple val(meta), path("${prefix}.[0-9]*.shuffled.fa"), emit: fasta_sets, optional: true // --layout per_set
    tuple val(meta), path("${prefix}.srna-shuffle.stats.json"), emit: stats
    tuple val("${task.process}"), val('degrseq'), eval('degrseq --version'), emit: versions_degrseq, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args     = task.ext.args ?: ''
    def seed_arg = seed != [] && !args.contains('--seed') ? "--seed ${seed}" : ''
    prefix       = task.ext.prefix ?: "${meta.id}"
    """
    degrseq srna-shuffle \\
        --fasta ${fasta} \\
        --prefix ${prefix} \\
        ${seed_arg} \\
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
