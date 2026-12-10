#!/usr/bin/env bash
# Cap mask + transcript coordinates for one sample (DL-091-DL-093).
# usage: cap_mask.sh <5P plus> <5P minus> <capped.bed> <transcript_table> <dominant list> <prefix> [--nanopare_compat]
set -euo pipefail
plus=$1; minus=$2; capped=$3; table=$4; dominant=$5; prefix=$6; shift 6
compat=0
while [ $# -gt 0 ]; do
    case $1 in
        --nanopare_compat) compat=1 ;;
        *) echo "cap_mask.sh: unknown option $1" >&2; exit 1 ;;
    esac
    shift
done
export LC_ALL=C
# dominant list: column 1, header skipped if present
awk -F'\t' 'NR==1 && $1=="transcript_id"{next}{print $1}' "$dominant" > ids.tmp.txt
# exon BED6 + offset (exonic nt before the exon, genomic order) + transcript length; IDs literal
awk 'BEGIN{FS=OFS="\t"} NR==FNR{k[$1]=1;next} ($5 in k){n=split($7,e,",");o=0;for(i=1;i<=n;i++){split(e[i],c,"-");print $1,c[1]-1,c[2],$5,0,$4,o,$8;o+=c[2]-c[1]+1}}' \
    ids.tmp.txt "$table" | sort -T . -k1,1 -k2,2n > exons.tmp.bed
for s in plus minus; do
    st=$([ "$s" = plus ] && echo + || echo -); bg=$([ "$s" = plus ] && echo "$plus" || echo "$minus")
    # compat masks the nt after the feature end too (known issue 5)
    awk -v st="$st" -v c="$compat" 'BEGIN{OFS="\t"} $6==st{print $1,$2,$3+(c==1)}' "$capped" | sort -T . -k1,1 -k2,2n > mask.$s.tmp.bed
    sort -T . -k1,1 -k2,2n "$bg" | bedtools subtract -a - -b mask.$s.tmp.bed > $s.tmp.bg
    awk -v st="$st" '$6==st' exons.tmp.bed > exons.$s.tmp.bed
    bedtools intersect -a exons.$s.tmp.bed -b $s.tmp.bg -wo -sorted
done | awk 'BEGIN{FS=OFS="\t"}{a=($2>$10?$2:$10); b=($3<$11?$3:$11)
    for(g=a;g<b;g++){t=$7+g-$2; if($6=="-") t=$8-1-t; print $4,t,$12}}' | sort -T . -t$'\t' -k1,1 -k2,2n > nt.tmp.tsv
if [ "$compat" = 1 ]; then
    # equal neighbours merged; a transcript whose only signal is at position 0 gets no row (known issue 20)
    awk 'BEGIN{FS=OFS="\t"}
        {if($1!=tx){if(tx!="" && p!=0) print tx,s,p+1,v; tx=$1; s=$2; p=$2; v=$3; next}
         if($3==v && $2==p+1){p=$2; next}
         print tx,s,p+1,v; s=$2; p=$2; v=$3}
        END{if(tx!="" && p!=0) print tx,s,p+1,v}' nt.tmp.tsv > "$prefix.transcript.capmasked.bedgraph"
else
    awk 'BEGIN{FS=OFS="\t"}{printf "%s\t%d\t%d\t%.4f\n",$1,$2,$2+1,$3}' nt.tmp.tsv > "$prefix.transcript.capmasked.bedgraph"
fi
rm -f ./*.tmp.*
