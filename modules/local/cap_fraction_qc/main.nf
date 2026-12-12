// Library cap-fraction QC (DL-078): uG / 5P in TSS windows (all and unique reads), without rRNA-near windows, internal exons, mito; rRNA share (DL-084).
// in:  [ meta, 5P +, 5P -, uG +, uG -, unique 5P +, unique 5P -, unique uG +, unique uG - ]; [ meta2, tss, tss_no_rrna, internal, rrna, mito ]
// out: row [ meta, <prefix>.cap_qc.tsv ] (one line, collected into the MultiQC table)
process CAP_FRACTION_QC {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/28/28d8f70fe5c80f4ee3ab8c5ae8eba64272c2876a992565af762eda435b1ef0c7/data'
        : 'community.wave.seqera.io/library/bedtools_coreutils_gawk:6ed646904196a3ec'}"

    input:
    tuple val(meta), path(ends_plus), path(ends_minus), path(cap_plus), path(cap_minus), path(uends_plus, stageAs: 'unique/*'), path(uends_minus, stageAs: 'unique/*'), path(ucap_plus, stageAs: 'unique/*'), path(ucap_minus, stageAs: 'unique/*')
    tuple val(meta2), path(tss), path(tss_no_rrna), path(internal), path(rrna), path(mito)

    output:
    tuple val(meta), path("${prefix}.cap_qc.tsv"), emit: row
    tuple val("${task.process}"), val('bedtools'), eval('bedtools --version | sed "s/bedtools v//"'), emit: versions_bedtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    """
    cap_fraction_qc.sh \\
        ${meta.id} \\
        ${ends_plus} ${ends_minus} ${cap_plus} ${cap_minus} \\
        ${uends_plus} ${uends_minus} ${ucap_plus} ${ucap_minus} \\
        ${tss} ${tss_no_rrna} ${internal} ${rrna} ${mito} \\
        ${args} \\
        > ${prefix}.cap_qc.tsv
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf '%s\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\tNA\\n' ${meta.id} > ${prefix}.cap_qc.tsv
    """
}
