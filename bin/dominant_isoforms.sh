#!/usr/bin/env bash
# Dominant isoform per gene from the group's 5P sums (DL-088-DL-090).
# usage: dominant_isoforms.sh <transcript_table> <plus.bedgraph> <minus.bedgraph> <prefix> [--nanopare_compat]
# table: gffread --table @chr,@start,@end,@strand,@id,@geneid,@exons,@covlen,@cdslen
set -euo pipefail
table=$1; plus=$2; minus=$3; prefix=$4; shift 4
compat=0
while [ $# -gt 0 ]; do
    case $1 in
        --nanopare_compat) compat=1 ;;
        *) echo "dominant_isoforms.sh: unknown option $1" >&2; exit 1 ;;
    esac
    shift
done
export LC_ALL=C
awk 'BEGIN{FS=OFS="\t"}{n=split($7,e,",");for(i=1;i<=n;i++){split(e[i],c,"-");print $1,c[1]-1,c[2],$5,0,$4}}' "$table" | sort -T . -k1,1 -k2,2n > exons.tmp.bed
for s in plus minus; do
    st=$([ "$s" = plus ] && echo + || echo -); bg=$([ "$s" = plus ] && echo "$plus" || echo "$minus")
    awk -v st="$st" '$6==st' exons.tmp.bed > exons.$s.tmp.bed
    sort -T . -k1,1 -k2,2n "$bg" > $s.tmp.bg
    bedtools intersect -a exons.$s.tmp.bed -b $s.tmp.bg -wo -sorted
done > overlaps.tmp.tsv
if [ "$compat" = 1 ]; then
    # gene = ID before the first '.'; position-0-only signal ignored; last ID with signal (known issues 17, 18, 20)
    awk 'BEGIN{FS=OFS="\t"} FILENAME==ARGV[1]{p0[$5]=($4=="+")?$2-1:$3-1; next}
        {a=($2>$8?$2:$8); b=($3<$9?$3:$9); if(b-a>1 || a!=p0[$4]) off[$4]=1} END{for(t in off) print t}' "$table" overlaps.tmp.tsv > signal.tmp.txt
    awk 'BEGIN{FS=OFS="\t"} NR==FNR{ok[$1]=1;next} ($5 in ok){g=$5; sub(/\..*$/,"",g); print g,$5,$8}' signal.tmp.txt "$table" \
        | sort -T . -t$'\t' -k1,1 -k2,2 | awk -F'\t' -v OFS='\t' '{last[$1]=$2; len[$1]=$3} END{for(g in last) print last[g],len[g]}' \
        | sort -T . -t$'\t' -k1,1 > "$prefix.dominant_isoforms.tsv"
else
    # most signal (4 decimals); ties: longest CDS, longest transcript, ID
    awk 'BEGIN{FS=OFS="\t"} NR==FNR{s[$4]+=$10*$11;next}
        {g=$6; if(g=="."||g==""||g==$5){g=$5; sub(/\.[0-9]+$/,"",g)}; n[g]++; printf "%s\t%s\t%.4f\t%d\t%d\n",g,$5,s[$5]+0,$8,$9}
        END{for(g in n) print g, n[g] > "isoforms.tmp.tsv"}' overlaps.tmp.tsv "$table" \
        | awk -F'\t' '$3>0' | sort -T . -t$'\t' -k1,1 -k3,3gr -k5,5nr -k4,4nr -k2,2 | awk -F'\t' '!seen[$1]++' > picks.tmp.tsv
    sort -T . -t$'\t' -k1,1 isoforms.tmp.tsv > iso.tmp.tsv
    sort -T . -t$'\t' -k1,1 picks.tmp.tsv | join -t$'\t' - iso.tmp.tsv \
        | awk 'BEGIN{FS=OFS="\t"; print "transcript_id","gene_id","signal","length","cds_length","isoforms"}{print $2,$1,$3,$4,$5,$6}' \
        | { IFS= read -r h; echo "$h"; sort -T . -t$'\t' -k1,1; } > "$prefix.dominant_isoforms.tsv"
    genes=$(cut -f1 iso.tmp.tsv | wc -l); multi=$(awk -F'\t' '$2>1' iso.tmp.tsv | wc -l); picked=$(( $(wc -l < "$prefix.dominant_isoforms.tsv") - 1 ))
    printf 'genes\tmulti_isoform_genes\tpicked\tno_signal\n%s\t%s\t%s\t%s\n' "$genes" "$multi" "$picked" "$((genes - picked))" > "$prefix.dominant_isoforms.stats.tsv"
fi
rm -f ./*.tmp.*
