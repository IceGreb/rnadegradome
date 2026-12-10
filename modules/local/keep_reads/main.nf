// All alignment lines of the reads that survive UMI dedup on their HI:1 line (DL-108).
// in:  [ meta, all.bam, dedup.bam ] (SAMTOOLS_SORT, UMITOOLS_DEDUP)
// out: bam [ meta, <prefix>.bam ] every line of the kept reads, coordinate order
process KEEP_READS {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/fd/fd73c502a58da98c6958ce766d2e9d9215fbb287a8f50a36ed53e189e7b5c4eb/data'
        : 'community.wave.seqera.io/library/samtools_coreutils:440cced270edefbc'}"

    input:
    tuple val(meta), path(bam), path(dedup)

    output:
    tuple val(meta), path("${prefix}.bam"), emit: bam
    tuple val("${task.process}"), val('samtools'), eval('samtools version | sed "1!d;s/.* //"'), emit: versions_samtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}.kept"
    """
    samtools view -@ ${task.cpus} ${dedup} | cut -f1 | LC_ALL=C sort -T . -u > names.txt
    samtools view -@ ${task.cpus} -b -N names.txt -o ${prefix}.bam ${bam}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.kept"
    """
    touch ${prefix}.bam
    """
}
