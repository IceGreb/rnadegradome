// EndCut step 1 (DL-027, DL-050): reads at predicted slice sites and the highest flank, per sample, sRNA set and window.
// in:  [ meta, transcript.capmasked.bedgraph, predicted sites BED ] (meta.set = real|shuffled, meta.window = 20|50)
// out: sites [ meta, <prefix>.window_<W>.sites.tsv ] (CLEAVAGE_STATS)
process CLEAVAGE_WINDOW {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/28/28d8f70fe5c80f4ee3ab8c5ae8eba64272c2876a992565af762eda435b1ef0c7/data'
        : 'community.wave.seqera.io/library/bedtools_coreutils_gawk:6ed646904196a3ec'}"

    input:
    tuple val(meta), path(bedgraph), path(sites)

    output:
    tuple val(meta), path("${prefix}.sites.tsv"), emit: sites
    tuple val("${task.process}"), val('bedtools'), eval('bedtools --version | sed "s/bedtools v//"'), emit: versions_bedtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}.${meta.set}.window_${meta.window}"
    """
    cleavage_window.sh ${bedgraph} ${sites} ${meta.window} ${prefix}.sites.tsv ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.${meta.set}.window_${meta.window}"
    """
    touch ${prefix}.sites.tsv
    """
}
