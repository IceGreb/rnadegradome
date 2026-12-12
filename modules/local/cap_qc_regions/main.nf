// Reference windows for the library cap-fraction QC (DL-078): representative TSS ±50 nt, same without rRNA ±10 kb, internal exons, rRNA, mito name.
// in:  [ meta, transcript table ]; [ meta2, annotation (raw GTF/GFF, for rRNA and the mito region) ]; [ meta3, fai ]
// out: regions [ meta, tss.bed, tss_no_rrna.bed, internal.bed, rrna.bed, mito.txt ] (CAP_FRACTION_QC)
process CAP_QC_REGIONS {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/28/28d8f70fe5c80f4ee3ab8c5ae8eba64272c2876a992565af762eda435b1ef0c7/data'
        : 'community.wave.seqera.io/library/bedtools_coreutils_gawk:6ed646904196a3ec'}"

    input:
    tuple val(meta), path(table)
    tuple val(meta2), path(annotation)
    tuple val(meta3), path(fai)

    output:
    tuple val(meta), path("${prefix}.tss.bed"), path("${prefix}.tss_no_rrna.bed"), path("${prefix}.internal.bed"), path("${prefix}.rrna.bed"), path("${prefix}.mito.txt"), emit: regions
    tuple val("${task.process}"), val('bedtools'), eval('bedtools --version | sed "s/bedtools v//"'), emit: versions_bedtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    """
    cap_qc_regions.sh ${table} ${annotation} ${fai} ${prefix} ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.tss.bed ${prefix}.tss_no_rrna.bed ${prefix}.internal.bed ${prefix}.rrna.bed
    echo > ${prefix}.mito.txt
    """
}
