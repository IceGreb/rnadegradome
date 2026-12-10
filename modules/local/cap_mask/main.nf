// Cap mask + transcript bedgraph per sample (DL-091-DL-093; spec package_build/19_11_2026_cap-mask_spec.md).
// in:  [ meta, 5P plus, 5P minus, capped.bed, dominant list ] (TSO-masked 5P in default, raw in compat); [ meta2, transcript table ]
// out: bedgraph [ meta, <prefix>.transcript.capmasked.bedgraph ] (CLEAVAGE_WINDOW)
process CAP_MASK {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/28/28d8f70fe5c80f4ee3ab8c5ae8eba64272c2876a992565af762eda435b1ef0c7/data'
        : 'community.wave.seqera.io/library/bedtools_coreutils_gawk:6ed646904196a3ec'}"

    input:
    tuple val(meta), path(plus), path(minus), path(capped), path(dominant)
    tuple val(meta2), path(table)

    output:
    tuple val(meta), path("${prefix}.transcript.capmasked.bedgraph"), emit: bedgraph
    tuple val("${task.process}"), val('bedtools'), eval('bedtools --version | sed "s/bedtools v//"'), emit: versions_bedtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    """
    cap_mask.sh ${plus} ${minus} ${capped} ${table} ${dominant} ${prefix} ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.transcript.capmasked.bedgraph
    """
}
