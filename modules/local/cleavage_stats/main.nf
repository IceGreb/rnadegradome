process CLEAVAGE_STATS {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d3/d306966cf2e617fb3892353b5d48e51c0b20fe3220158524e128df1fc57632c4/data'
        : 'community.wave.seqera.io/library/degrseq:0.1.0--58ec54e1dc9aab9c'}"

    input:
    tuple val(meta), path(real_w20), path(real_w50), path(shuffled_w20), path(shuffled_w50)
    tuple val(meta2), path(srna_table)
    tuple val(meta3), path(precursors)
    tuple val(meta4), path(validated_targets)
    tuple val(meta5), path(gene_aliases)

    output:
    tuple val(meta), path("${prefix}.{miRNA,tasiRNA}.detected_sites.tsv"), emit: detected
    tuple val(meta), path("${prefix}.{miRNA,tasiRNA}.significant_sites.tsv"), emit: significant
    tuple val(meta), path("${prefix}.{miRNA,tasiRNA}.window_tests.tsv"), emit: window_tests
    tuple val(meta), path("${prefix}.{miRNA,tasiRNA}.shuffled_values.tsv"), emit: shuffled_values
    tuple val(meta), path("${prefix}.cleavage-stats.stats.json"), emit: stats
    tuple val("${task.process}"), val('degrseq'), eval('degrseq --version'), emit: versions_degrseq, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args       = task.ext.args ?: ''
    prefix         = task.ext.prefix ?: "${meta.id}"
    def precursor  = precursors ? "--precursors ${precursors}" : ''
    def validated  = validated_targets ? "--validated_targets ${validated_targets}" : ''
    def aliases    = gene_aliases ? "--gene_aliases ${gene_aliases}" : ''
    """
    degrseq cleavage-stats \\
        --real_sites_w20 ${real_w20} \\
        --real_sites_w50 ${real_w50} \\
        --shuffled_sites_w20 ${shuffled_w20} \\
        --shuffled_sites_w50 ${shuffled_w50} \\
        --srna_table ${srna_table} \\
        ${precursor} \\
        ${validated} \\
        ${aliases} \\
        --prefix ${prefix} \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    for cls in miRNA tasiRNA; do
        touch ${prefix}.\$cls.detected_sites.tsv ${prefix}.\$cls.significant_sites.tsv
        touch ${prefix}.\$cls.window_tests.tsv ${prefix}.\$cls.shuffled_values.tsv
    done
    touch ${prefix}.cleavage-stats.stats.json
    """
}
