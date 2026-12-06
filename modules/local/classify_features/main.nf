// Annotation class (S P D U I A IA N) of each feature, joined onto the cap-class split (DL-081; cap-class spec "Pipeline context").
// in:  [ meta, peaks.bed, capped.bed, noncapped.bed ] (CAP_CLASS); class BEDs from PREPARE_GENOME; val upstream (params.upstream)
// out: capped, noncapped (10 columns, renamed 5P.capped.N / 5P.noncapped.N); features [ meta, <prefix>.5P_features.bed ]
process CLASSIFY_FEATURES {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(peaks), path(capped), path(noncapped)
    tuple val(meta2), path(single_exon_genes)
    tuple val(meta3), path(terminal_exons)
    tuple val(meta4), path(exons_by_gene)
    val upstream

    output:
    tuple val(meta), path("*.capped.classified.bed"), emit: capped
    tuple val(meta), path("*.noncapped.classified.bed"), emit: noncapped
    tuple val(meta), path("*.5P_features.bed"), emit: features
    tuple val("${task.process}"), val('bedtools'), eval('bedtools --version | sed "s/bedtools v//"'), emit: versions_bedtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def compat = args.contains('--nanopare_compat') ? 1 : 0
    """
    classify_features.sh ${peaks} ${capped} ${noncapped} ${single_exon_genes} ${terminal_exons} ${exons_by_gene} ${upstream} ${prefix} ${compat}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.capped.classified.bed ${prefix}.noncapped.classified.bed ${prefix}.5P_features.bed
    """
}
