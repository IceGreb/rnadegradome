#!/usr/bin/env bash
# Per-gene 5P read counts in capped features and in exons outside capped features (DL-119, DL-121).
# usage: gene_counts.sh <capped.classified.bed> <exons_by_gene.bed> <prefix> [--nanopare_compat] <name> <5P plus> <5P minus> [<name> <plus> <minus> ...]
# Capped regions: capped features of class S P D U I (gene = column 7, class = column 9).
# Noncapped regions: exons (merged per gene, column 4) minus all capped features on the same strand.
# Default: half-open intervals; each gene counted on its own strand's track; one column per sample; length = nt counted.
# Compat (endClass.sh l.396-412 + bed_feature_coverage.py): class S excluded, end + 1 nt, one column per sample and
#   track (<name>.plus ... <name>.minus) whatever the gene strand; genes with no track value print 0, others Python-style floats.
# out: <prefix>.capped.counts.tsv, <prefix>.noncapped.counts.tsv
set -euo pipefail
capped=$1; exons=$2; prefix=$3; shift 3
compat=0
if [ "${1:-}" = "--nanopare_compat" ]; then compat=1; shift; fi
if [ $(( $# % 3 )) -ne 0 ] || [ $# -eq 0 ]; then
    echo "gene_counts.sh: expected <name> <plus> <minus> triplets after the options" >&2; exit 1
fi
export LC_ALL=C
names=(); plus=(); minus=()
while [ $# -gt 0 ]; do names+=("$1"); plus+=("$2"); minus+=("$3"); shift 3; done

classes=$([ "$compat" = 1 ] && echo "PIUD" || echo "SPIUD")
awk -v cl="$classes" -v c="$compat" 'BEGIN{FS=OFS="\t"} index(cl, $9) && length($9)==1 {print $1,$2,$3+c,$7,0,$6}' "$capped" > capped.tmp.bed
bedtools subtract -s -a "$exons" -b "$capped" | awk -v c="$compat" 'BEGIN{FS=OFS="\t"}{print $1,$2,$3+c,$4,0,$6}' > noncapped.tmp.bed

for kind in capped noncapped; do
    # chrom and strand of a gene: its first region in file order (as the original)
    awk 'BEGIN{FS=OFS="\t"} !($4 in s){s[$4]=1; print $4,$1,$6}' "$kind.tmp.bed" > "$kind.genes.tmp.tsv"
    # union of each gene's regions, so overlapping regions count once
    sort -t$'\t' -k4,4 -k1,1 -k2,2n "$kind.tmp.bed" | awk 'BEGIN{FS=OFS="\t"}
        $4==g && $1==ch && $2<=e {if($3>e) e=$3; next}
        {if(NR>1) print ch,b,e,g,0,st; ch=$1; b=$2; e=$3; g=$4; st=$6}
        END{if(NR>0) print ch,b,e,g,0,st}' > "$kind.union.tmp.bed"
    # per track: gene, sum of value x overlap, number of covered nt
    : > "$kind.sums.tmp.tsv"
    for i in "${!names[@]}"; do
        for track in plus minus; do
            f=$([ "$track" = plus ] && echo "${plus[$i]}" || echo "${minus[$i]}")
            # exact duplicate lines count once: the original stores one value per nt, and its masked tracks repeat lines
            # (known issue 4: bedgraph_mask.py writes a split row whole, once per piece); bedtools subtract tracks have none
            awk 'BEGIN{FS=OFS="\t"} $0!~/^(#|track)/ && !seen[$0]++' "$f" > track.tmp.bedgraph
            if [ -s "$kind.union.tmp.bed" ]; then
                bedtools intersect -wao -a "$kind.union.tmp.bed" -b track.tmp.bedgraph \
                    | awk -v n="${names[$i]}" -v t="$track" 'BEGIN{FS=OFS="\t"}
                        {len[$4]+=0} $NF>0{sum[$4]+=$10*$NF; cov[$4]=1}
                        END{for(g in len) print g, n, t, sprintf("%.17g", sum[g]+0), (g in cov)}' >> "$kind.sums.tmp.tsv"
            fi
        done
    done
    awk 'BEGIN{FS=OFS="\t"}{len[$4]+=$3-$2} END{for(g in len) print g,len[g]}' "$kind.union.tmp.bed" > "$kind.len.tmp.tsv"
    awk -v c="$compat" -v names="$(IFS=,; echo "${names[*]}")" 'BEGIN{FS=OFS="\t"; n=split(names, N, ",")
            if (c) { h="feature\tchrom\tstrand"; for(i=1;i<=n;i++) h=h "\t" N[i] ".plus"; for(i=1;i<=n;i++) h=h "\t" N[i] ".minus" }
            else   { h="gene\tchrom\tstrand\tlength"; for(i=1;i<=n;i++) h=h "\t" N[i] }
            print h }
        # Python float style, 15 significant digits (sums can differ from the original in the 16th digit: summation order)
        function pyfloat(x, s) { s=sprintf("%.15g", x); return (s ~ /[.e]/) ? s : s ".0" }
        function num(x, s) { if (x==int(x)) return sprintf("%d", x); s=sprintf("%.4f", x); sub(/0+$/, "", s); return s }
        FILENAME ~ /sums/ {v[$1 FS $2 FS $3]=$4; cv[$1 FS $2 FS $3]=$5; next}
        FILENAME ~ /len/  {L[$1]=$2; next}
        {
            row=$1 FS $2 FS $3
            if (c) {
                for(t=1;t<=2;t++) for(i=1;i<=n;i++) { k=$1 FS N[i] FS (t==1?"plus":"minus"); row=row FS (cv[k] ? pyfloat(v[k]) : "0") }
            } else {
                row=row FS L[$1]
                for(i=1;i<=n;i++) row=row FS num(v[$1 FS N[i] FS ($3=="-"?"minus":"plus")]+0)
            }
            print row
        }' "$kind.sums.tmp.tsv" "$kind.len.tmp.tsv" <(sort -t$'\t' -k1,1 "$kind.genes.tmp.tsv") > "$prefix.$kind.counts.tsv"
done
rm -f ./*.tmp.*
