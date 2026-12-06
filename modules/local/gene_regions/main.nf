// Gene regions for SCALE_FACTOR (specs/scale-factor.md --regions): exons of each transcript + buffer nt flanks, merged per gene and strand.
// in:  [ meta, transcript table ] from gffread --table @chr,@start,@end,@strand,@id,@geneid,@exons (PREPARE_GENOME GFFREAD_TABLE); val buffer (params.scale_factor_buffer)
// out: bed [ meta, <prefix>.gene_regions.bed ] BED6 (chrom, start, end, gene_id, 0, strand), sorted
process GENE_REGIONS {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/bedtools:2.31.1--hf5e1c6e_0'
        : 'quay.io/biocontainers/bedtools:2.31.1--hf5e1c6e_0'}"

    input:
    tuple val(meta), path(table)
    val buffer

    output:
    tuple val(meta), path("*.gene_regions.bed"), emit: bed
    tuple val("${task.process}"), val('bedtools'), eval('bedtools --version | sed "s/bedtools v//"'), emit: versions_bedtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    // chrom, gene and strand joined into one key (\\037) so bedtools merge never joins two genes
    """
    awk -v b=${buffer} 'BEGIN { FS = OFS = "\\t" }
    {
        gene = \$6
        if (gene == "." || gene == "" || gene == \$5) { gene = \$5; sub(/\\.[0-9]+\$/, "", gene) }
        key = \$1 "\\037" gene "\\037" \$4
        n = split(\$7, e, ",")
        for (i = 1; i <= n; i++) { split(e[i], c, "-"); print key, c[1] - 1, c[2] }
        s = \$2 - 1 - b; if (s < 0) s = 0
        print key, s, \$2 - 1
        print key, \$3, \$3 + b
    }' ${table} \\
        | LC_ALL=C sort -k1,1 -k2,2n \\
        | bedtools merge -i - \\
        | awk 'BEGIN { FS = OFS = "\\t" } { split(\$1, k, "\\037"); print k[1], \$2, \$3, k[2], 0, k[3] }' \\
        | LC_ALL=C sort -k1,1 -k2,2n -k4,4 -k6,6 > ${prefix}.gene_regions.bed
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.gene_regions.bed
    """
}
