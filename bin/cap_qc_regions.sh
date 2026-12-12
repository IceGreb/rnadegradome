#!/usr/bin/env bash
# Reference windows for the library cap-fraction QC (DL-078).
# usage: cap_qc_regions.sh <transcript_table> <annotation gtf/gff[.gz]> <fai> <prefix>
#        [--mito_name NAME] [--tss_half 50] [--rrna_pad 10000] [--internal_min 500]
# out: <prefix>.tss.bed, <prefix>.tss_no_rrna.bed, <prefix>.internal.bed, <prefix>.rrna.bed (BED6, merged per strand), <prefix>.mito.txt
set -euo pipefail
table=$1; annot=$2; fai=$3; prefix=$4; shift 4
mito=""; half=50; rpad=10000; imin=500
while [ $# -gt 0 ]; do
    case $1 in
        --mito_name) mito=$2; shift ;;
        --tss_half) half=$2; shift ;;
        --rrna_pad) rpad=$2; shift ;;
        --internal_min) imin=$2; shift ;;
        *) echo "cap_qc_regions.sh: unknown option $1" >&2; exit 1 ;;
    esac
    shift
done
export LC_ALL=C
cat_annot() { case $annot in *.gz) gzip -cd "$annot" ;; *) cat "$annot" ;; esac; }

# mitochondrial sequence: --mito_name, else a GFF region with genome=mitochondrion, else a usual name
if [ -z "$mito" ]; then
    mito=$(cat_annot | awk -F'\t' '$3=="region" && $9 ~ /genome=mitochondrion/ {print $1; exit}')
fi
if [ -z "$mito" ]; then
    mito=$(awk -F'\t' 'tolower($1) ~ /^(chr)?(m|mt|mito|mitochondrion)$/ {print $1; exit}' "$fai")
fi
printf '%s\n' "$mito" > "$prefix.mito.txt"

# BED6 on stdin -> merged per strand, BED6; empty in, empty out
merge() {
    sort -T . -k1,1 -k2,2n > m.tmp.bed
    if [ -s m.tmp.bed ]; then
        bedtools merge -i m.tmp.bed -s -c 6 -o distinct | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,".",0,$4}' | sort -T . -k1,1 -k2,2n
    fi
}

# rRNA: feature type rRNA or an rRNA biotype
cat_annot | awk -F'\t' 'BEGIN{OFS="\t"} !/^#/ && NF>=9 && ($3=="rRNA" || $9 ~ /(gene|transcript)_biotype[= ]"?rRNA"?/ || $9 ~ /biotype=rRNA/) {print $1,$4-1,$5,".",0,$7}' \
    | merge > "$prefix.rrna.bed"

# one transcript per gene: longest CDS, then longest transcript, then smallest ID (DL-077 tie-break); mito excluded
awk -F'\t' -v m="$mito" 'BEGIN{OFS="\t"} $1!=m {
        g=$6; if (g=="." || g=="" || g==$5) { g=$5; sub(/\.[0-9]+$/, "", g) }
        print g, $9+0, $8+0, $5, $1, $2, $3, $4 }' "$table" \
    | sort -T . -t$'\t' -k1,1 -k2,2nr -k3,3nr -k4,4 | awk -F'\t' '!seen[$1]++' > rep.tmp.tsv

win() { awk -v h="$1" 'BEGIN{FS=OFS="\t"} NR==FNR{len[$1]=$2;next}
        { p=($8=="+") ? $6-1 : $7-1; a=p-h; if (a<0) a=0; b=p+h+1; if (b>len[$5]) b=len[$5]; print $5,a,b,".",0,$8 }' "$fai" -; }
win "$half" < rep.tmp.tsv | merge > "$prefix.tss.bed"
awk -v p="$rpad" 'BEGIN{OFS="\t"}{a=$2-p; if (a<0) a=0; print $1,a,$3+p}' "$prefix.rrna.bed" > rrna_pad.tmp.bed
if [ -s rrna_pad.tmp.bed ]; then
    bedtools intersect -a "$prefix.tss.bed" -b rrna_pad.tmp.bed -v > "$prefix.tss_no_rrna.bed"
else
    cp "$prefix.tss.bed" "$prefix.tss_no_rrna.bed"
fi

# internal exon positions: exons further than --internal_min from every same-strand transcript start
awk -F'\t' -v m="$mito" 'BEGIN{OFS="\t"} $1!=m { n=split($7,e,","); for(i=1;i<=n;i++){split(e[i],c,"-"); print $1,c[1]-1,c[2],".",0,$4} }' "$table" | merge > exons.tmp.bed
awk -F'\t' -v m="$mito" 'BEGIN{OFS="\t"} $1!=m {print "x",0,0,$5,$1,$2,$3,$4}' "$table" | win "$imin" | merge > starts.tmp.bed
if [ -s starts.tmp.bed ]; then
    bedtools subtract -a exons.tmp.bed -b starts.tmp.bed -s > "$prefix.internal.bed"
else
    cp exons.tmp.bed "$prefix.internal.bed"
fi
rm -f *.tmp.*
