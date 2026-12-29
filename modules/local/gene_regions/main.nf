// Gene regions for SCALE_FACTOR (specs/scale-factor.md --regions): exons of each transcript + buffer nt flanks, merged per gene and strand.
// in:  [ meta, transcript table ] from gffread --table @chr,@start,@end,@strand,@id,@geneid,@exons (PREPARE_GENOME GFFREAD_TABLE); flank size via ext.args `-v buffer=<nt>` (default 0)
// out: bed [ meta, <prefix>.gene_regions.bed ] BED6 (chrom, start, end, gene_id, 0, strand), sorted
process GENE_REGIONS {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/28/28d8f70fe5c80f4ee3ab8c5ae8eba64272c2876a992565af762eda435b1ef0c7/data'
        : 'community.wave.seqera.io/library/bedtools_coreutils_gawk:6ed646904196a3ec'}"

    input:
    tuple val(meta), path(table)

    output:
    tuple val(meta), path("${prefix}.gene_regions.bed"), emit: bed
    tuple val("${task.process}"), val('bedtools'), eval('bedtools --version | sed "s/bedtools v//"'), emit: versions_bedtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    // chrom, gene and strand joined into one key (\\037) so bedtools merge never joins two genes
    // no zero-length flank rows: bedtools merge widens them by 1 nt (start -1 at chromosome position 1)
    """
    awk ${args} 'BEGIN { FS = OFS = "\\t"; b = buffer + 0 }
    {
        gene = \$6
        if (gene == "." || gene == "" || gene == \$5) { gene = \$5; sub(/\\.[0-9]+\$/, "", gene) }
        key = \$1 "\\037" gene "\\037" \$4
        n = split(\$7, e, ",")
        for (i = 1; i <= n; i++) { split(e[i], c, "-"); print key, c[1] - 1, c[2] }
        s = \$2 - 1 - b; if (s < 0) s = 0
        if (s < \$2 - 1) print key, s, \$2 - 1
        if (b > 0) print key, \$3, \$3 + b
    }' ${table} \\
        | LC_ALL=C sort -T . -k1,1 -k2,2n \\
        | bedtools merge -i - \\
        | awk 'BEGIN { FS = OFS = "\\t" } { split(\$1, k, "\\037"); print k[1], \$2, \$3, k[2], 0, k[3] }' \\
        | LC_ALL=C sort -T . -k1,1 -k2,2n -k4,4 -k6,6 > ${prefix}.gene_regions.bed
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.gene_regions.bed
    """
}
