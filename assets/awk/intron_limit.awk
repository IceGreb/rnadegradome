# gffread --table (column 7 = exons) -> STAR --alignIntronMax: 99.9th percentile of annotated introns, at least 10000 (DL-082)
BEGIN { FS = "\t" }
{
    n = split($7, e, ",")
    for (i = 2; i <= n; i++) { split(e[i - 1], a, "-"); split(e[i], b, "-"); m++; len[m] = b[1] - a[2] - 1 }
}
END {
    v = 10000
    if (m) { asort(len); k = int(0.999 * m + 0.999999); if (k < 1) k = 1; if (len[k] > v) v = len[k] }
    print v
}
