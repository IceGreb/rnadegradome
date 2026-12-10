// Annotation class (S P D U I A IA N) of each feature, joined onto the cap-class split (DL-081; cap-class spec "Pipeline context").
// in:  [ meta, peaks.bed, capped.bed, noncapped.bed ] (CAP_CLASS); class BEDs from PREPARE_GENOME; `--upstream <nt>` via ext.args
// out: capped, noncapped (10 columns, renamed 5P.capped.N / 5P.noncapped.N); features [ meta, <prefix>.5P_features.bed ]
process CLASSIFY_FEATURES {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/28/28d8f70fe5c80f4ee3ab8c5ae8eba64272c2876a992565af762eda435b1ef0c7/data'
        : 'community.wave.seqera.io/library/bedtools_coreutils_gawk:6ed646904196a3ec'}"

    input:
    tuple val(meta), path(peaks), path(capped), path(noncapped)
    tuple val(meta2), path(single_exon_genes)
    tuple val(meta3), path(terminal_exons)
    tuple val(meta4), path(exons_by_gene)

    output:
    tuple val(meta), path("${prefix}.capped.classified.bed"), emit: capped
    tuple val(meta), path("${prefix}.noncapped.classified.bed"), emit: noncapped
    tuple val(meta), path("${prefix}.5P_features.bed"), emit: features
    tuple val("${task.process}"), val('bedtools'), eval('bedtools --version | sed "s/bedtools v//"'), emit: versions_bedtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    """
    classify_features.sh ${peaks} ${capped} ${noncapped} ${single_exon_genes} ${terminal_exons} ${exons_by_gene} ${prefix} ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.capped.classified.bed ${prefix}.noncapped.classified.bed ${prefix}.5P_features.bed
    """
}
