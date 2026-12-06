// All alignment lines of the reads that survive UMI dedup on their HI:1 line (DL-108).
// in:  [ meta, all.bam, dedup.bam ] (SAMTOOLS_SORT, UMITOOLS_DEDUP)
// out: bam [ meta, <prefix>.bam ] every line of the kept reads, coordinate order
process KEEP_READS {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"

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
    samtools view -@ ${task.cpus} ${dedup} | cut -f1 | LC_ALL=C sort -u > names.txt
    samtools view -@ ${task.cpus} -b -N names.txt -o ${prefix}.bam ${bam}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.kept"
    """
    touch ${prefix}.bam
    """
}
