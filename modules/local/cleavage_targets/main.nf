// Degradome-first GSTAr targets: transcript windows around every position with reads in any sample (ext.args = margin in nt).
// in:  [ meta, cap-masked transcript bedgraphs of all samples ], [ meta2, transcriptome FASTA (plain) ]
// out: fasta [ meta, <prefix>.windows.fa ] (GSTAR_*), bed [ meta, <prefix>.windows.bed ], stats [ meta, <prefix>.windows_stats.tsv ]
process CLEAVAGE_TARGETS {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/28/28d8f70fe5c80f4ee3ab8c5ae8eba64272c2876a992565af762eda435b1ef0c7/data'
        : 'community.wave.seqera.io/library/bedtools_coreutils_gawk:6ed646904196a3ec'}"

    input:
    tuple val(meta), path(bedgraphs, stageAs: 'bedgraphs/*')
    tuple val(meta2), path(transcriptome)

    output:
    tuple val(meta), path("${prefix}.windows.fa"), emit: fasta
    tuple val(meta), path("${prefix}.windows.bed"), emit: bed
    tuple val(meta), path("${prefix}.windows_stats.tsv"), emit: stats
    tuple val("${task.process}"), val('bedtools'), eval('bedtools --version | sed "s/bedtools v//"'), emit: versions_bedtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def margin = task.ext.args ?: '35'
    prefix     = task.ext.prefix ?: "${meta.id}"
    """
    cleavage_targets.sh ${margin} ${transcriptome} ${prefix} ${bedgraphs}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.windows.fa ${prefix}.windows.bed ${prefix}.windows_stats.tsv
    """
}
