# merged exons_by_gene BED -> genes with exactly one merged interval, input order kept
# multi-gene intervals (A;B) count for their first name, as nanoPARE did
BEGIN { FS = OFS = "\t" }
{
    split($4, names, ";")
    count[names[1]]++
    line[NR] = $0
    key[NR] = names[1]
}
END { for (i = 1; i <= NR; i++) if (count[key[i]] == 1) print line[i] }
