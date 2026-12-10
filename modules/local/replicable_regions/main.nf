// Replicable 5' end regions of one condition (DL-081, DL-083; cap-class spec "Pipeline context").
// in:  [ meta, end_features.bed list ] (KDE_PEAKS, one per replicate, named <sample>.*)
// out: bed [ meta, <prefix>.replicable.bed ] BED6 (CAP_CLASS --features)
process REPLICABLE_REGIONS {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/28/28d8f70fe5c80f4ee3ab8c5ae8eba64272c2876a992565af762eda435b1ef0c7/data'
        : 'community.wave.seqera.io/library/bedtools_coreutils_gawk:6ed646904196a3ec'}"

    input:
    tuple val(meta), path(features)

    output:
    tuple val(meta), path("${prefix}.replicable.bed"), emit: bed
    tuple val("${task.process}"), val('bedtools'), eval('bedtools --version | sed "s/bedtools v//"'), emit: versions_bedtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    """
    replicable_regions.sh ${prefix} ${features} ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.replicable.bed
    """
}
