# gffread --table @chr,@start,@end,@strand,@id,@geneid,@exons -> one BED6 line per exon, named by gene
BEGIN { FS = OFS = "\t" }
{
    gene = $6
    # gene-less transcripts (e.g. TAIR transposable_element_gene): gene_id falls back to transcript_id
    if (gene == "." || gene == "" || gene == $5) { gene = $5; sub(/\.[0-9]+$/, "", gene) }
    n = split($7, exons, ",")
    for (i = 1; i <= n; i++) {
        split(exons[i], c, "-")
        print $1, c[1] - 1, c[2], gene, 0, $4
    }
}
