// degrseq kde-peaks (specs/kde-peaks.md), per sample.
// in:  [ meta, 5P ends plus, 5P ends minus (TSO-masked), BODY ends plus, BODY ends minus, scale factor file ] (SCALE_FACTOR.out.factor); [ meta2, chromosome sizes ] (PREPARE_GENOME sizes)
// out: features [ meta, <prefix>.end_features.bed ] (replicable-regions module before CAP_CLASS); density (optional, --write_density); stats
process KDE_PEAKS {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d3/d306966cf2e617fb3892353b5d48e51c0b20fe3220158524e128df1fc57632c4/data'
        : 'community.wave.seqera.io/library/degrseq:0.1.0--58ec54e1dc9aab9c'}"

    input:
    tuple val(meta), path(ends_plus), path(ends_minus), path(body_plus), path(body_minus), path(scale_factor)
    tuple val(meta2), path(sizes)

    output:
    tuple val(meta), path("${prefix}.end_features.bed"), emit: features
    tuple val(meta), path("${prefix}.density_plus.bedgraph"), path("${prefix}.density_minus.bedgraph"), emit: density, optional: true
    tuple val(meta), path("${prefix}.kde-peaks.stats.json"), emit: stats
    tuple val("${task.process}"), val('degrseq'), eval('degrseq --version'), emit: versions_degrseq, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    degrseq kde-peaks \\
        --ends_plus ${ends_plus} \\
        --ends_minus ${ends_minus} \\
        --body_plus ${body_plus} \\
        --body_minus ${body_minus} \\
        --scale_factor ${scale_factor} \\
        --lengths ${sizes} \\
        --prefix ${prefix} \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.end_features.bed ${prefix}.kde-peaks.stats.json
    """
}
