// degrseq cap-class (specs/cap-class.md), per replicate group.
// in:  [ meta, 5P plus list, 5P minus list, uG plus list, uG minus list, replicable regions BED6 ]: lists in the same replicate order (TSO-masked 5P and uG); [ meta2, chromosome sizes ]
// out: sums [ meta, 5P plus, 5P minus ] (dominant-isoforms module); ug_sums; peaks (class-assignment module); capped (cap mask; columns 1-3, 6); noncapped; stats
process CAP_CLASS {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d3/d306966cf2e617fb3892353b5d48e51c0b20fe3220158524e128df1fc57632c4/data'
        : 'community.wave.seqera.io/library/degrseq:0.1.0--58ec54e1dc9aab9c'}"

    input:
    tuple val(meta), path(ends_plus, stageAs: 'ep?/*'), path(ends_minus, stageAs: 'em?/*'), path(ug_plus, stageAs: 'up?/*'), path(ug_minus, stageAs: 'um?/*'), path(features)
    tuple val(meta2), path(sizes)

    output:
    tuple val(meta), path("${prefix}.plus.bedgraph"), path("${prefix}.minus.bedgraph"), emit: sums
    tuple val(meta), path("${prefix}.uG.plus.bedgraph"), path("${prefix}.uG.minus.bedgraph"), emit: ug_sums
    tuple val(meta), path("${prefix}.peaks.bed"), emit: peaks
    tuple val(meta), path("${prefix}.capped.bed"), emit: capped
    tuple val(meta), path("${prefix}.noncapped.bed"), emit: noncapped
    tuple val(meta), path("${prefix}.cap-class.stats.json"), emit: stats
    tuple val("${task.process}"), val('degrseq'), eval('degrseq --version'), emit: versions_degrseq, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def ep   = [ends_plus].flatten().join(' ')
    def em   = [ends_minus].flatten().join(' ')
    def up   = [ug_plus].flatten().join(' ')
    def um   = [ug_minus].flatten().join(' ')
    prefix   = task.ext.prefix ?: "${meta.id}"
    """
    degrseq cap-class \\
        --ends_plus ${ep} \\
        --ends_minus ${em} \\
        --ug_plus ${up} \\
        --ug_minus ${um} \\
        --features ${features} \\
        --lengths ${sizes} \\
        --prefix ${prefix} \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.plus.bedgraph ${prefix}.minus.bedgraph ${prefix}.uG.plus.bedgraph ${prefix}.uG.minus.bedgraph
    touch ${prefix}.peaks.bed ${prefix}.capped.bed ${prefix}.noncapped.bed ${prefix}.cap-class.stats.json
    """
}
