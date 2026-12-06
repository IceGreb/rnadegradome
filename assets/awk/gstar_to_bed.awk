# GSTAr.pl -t output -> predicted slice sites, Allen score <= max_allen (default 6): transcript, slice - 1, slice, sRNA (shuffle suffix stripped), score
# sorted as LC_ALL=C sort -k1,1 -k2,2n: GSTAr's order of tied rows varies between runs (DL-107); gawk
BEGIN { FS = "[ \t]+"; OFS = "\t"; if (max_allen == "") max_allen = 6 }
/^#/ || $1 == "Query" || NF < 9 { next }
$9 <= max_allen {
    split($1, q, "_shuffled")
    row = $2 OFS ($5 - 1) OFS $5 OFS q[1] OFS $9
    key[++n] = sprintf("%s\t%012d\t%s", $2, $5 - 1, row)
}
END {
    m = asort(key)
    for (i = 1; i <= m; i++) { sub(/^[^\t]*\t[^\t]*\t/, "", key[i]); print key[i] }
}
