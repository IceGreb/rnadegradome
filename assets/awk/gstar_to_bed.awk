# GSTAr.pl -t output -> predicted slice sites, Allen score <= max_allen (default 6): transcript, slice - 1, slice, sRNA (shuffle suffix stripped), score
# sorted as LC_ALL=C sort -k1,1 -k2,2n: GSTAr's order of tied rows varies between runs (DL-107); gawk
# -v windows=1: targets named <transcript>:<start>-<end> (0-based start, CLEAVAGE_TARGETS) are mapped back to transcript coordinates
BEGIN { FS = "[ \t]+"; OFS = "\t"; if (max_allen == "") max_allen = 6 }
/^#/ || $1 == "Query" || NF < 9 { next }
$9 <= max_allen {
    split($1, q, "_shuffled")
    tx = $2; slice = $5
    if (windows && match(tx, /:[0-9]+-[0-9]+$/)) {
        s = substr(tx, RSTART + 1); sub(/-.*/, "", s)
        tx = substr(tx, 1, RSTART - 1); slice += s
    }
    row = tx OFS (slice - 1) OFS slice OFS q[1] OFS $9
    key[++n] = sprintf("%s\t%012d\t%s", tx, slice - 1, row)
}
END {
    m = asort(key)
    for (i = 1; i <= m; i++) { sub(/^[^\t]*\t[^\t]*\t/, "", key[i]); print key[i] }
}
