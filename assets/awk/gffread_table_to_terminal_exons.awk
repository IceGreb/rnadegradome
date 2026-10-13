# gffread --table @chr,@start,@end,@strand,@id,@geneid,@exons -> 5'-most exon of each transcript as BED6, named by gene
BEGIN { FS = OFS = "\t" }
{
    gene = $6
    if (gene == "." || gene == "" || gene == $5) { gene = $5; sub(/\.[0-9]+$/, "", gene) }
    n = split($7, exons, ",")
    # gffread lists exons in ascending order: 5'-most is the first on +, the last on -
    split(exons[$4 == "-" ? n : 1], c, "-")
    print $1, c[1] - 1, c[2], gene, 0, $4
}
