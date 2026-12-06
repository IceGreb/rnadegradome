// Replicable 5' end regions of one condition (DL-081, DL-083; cap-class spec "Pipeline context").
// in:  [ meta, end_features.bed list ] (KDE_PEAKS, one per replicate, named <sample>.*)
// out: bed [ meta, <prefix>.replicable.bed ] BED6 (CAP_CLASS --features)
process REPLICABLE_REGIONS {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(features)

    output:
    tuple val(meta), path("*.replicable.bed"), emit: bed
    tuple val("${task.process}"), val('bedtools'), eval('bedtools --version | sed "s/bedtools v//"'), emit: versions_bedtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def compat = args.contains('--nanopare_compat') ? 1 : 0
    """
    replicable_regions.sh ${prefix} ${compat} ${features}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.replicable.bed
    """
}
