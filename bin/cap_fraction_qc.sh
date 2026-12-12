#!/usr/bin/env bash
# Library cap-fraction QC (DL-078): uG / 5P (%) in reference windows, all reads and unique reads; rRNA share of 5P (DL-084).
# usage: cap_fraction_qc.sh <sample> <5P+> <5P-> <uG+> <uG-> <unique 5P+> <unique 5P-> <unique uG+> <unique uG->
#        <tss.bed> <tss_no_rrna.bed> <internal.bed> <rrna.bed> <mito.txt> [--ug_pad N]
# out (stdout): one TSV row: sample, tss, tss_unique, tss_no_rrna, internal, mito (uG % of 5P), tss_no_rrna / internal, rrna_5p (% of all 5P); NA if no 5P
set -euo pipefail
sample=$1; p5=$2; m5=$3; pu=$4; mu=$5; up5=$6; um5=$7; upu=$8; umu=$9; tss=${10}; tssnr=${11}; internal=${12}; rrna=${13}; mitof=${14}; shift 14
pad=0
while [ $# -gt 0 ]; do
    case $1 in
        --ug_pad) pad=$2; shift ;;
        *) echo "cap_fraction_qc.sh: unknown option $1" >&2; exit 1 ;;
    esac
    shift
done
export LC_ALL=C
mito=$(head -n1 "$mitof")
# sorted copies t1..t8: all 5P +/-, all uG +/-, unique 5P +/-, unique uG +/-
i=0
for f in "$p5" "$m5" "$pu" "$mu" "$up5" "$um5" "$upu" "$umu"; do i=$((i+1)); sort -T . -k1,1 -k2,2n "$f" > "t$i.s.tmp"; done

# per-nt sum of a stranded track pair over the windows of one strand (windows merged, so no double counting)
wsum() { # plus minus windows pad
    local tot=0 st bg
    for st in + -; do
        bg=$([ "$st" = + ] && echo "$1" || echo "$2")
        awk -v st="$st" -v p="$4" 'BEGIN{OFS="\t"} $6==st {a=$2-p; if (a<0) a=0; print $1,a,$3+p}' "$3" \
            | sort -T . -k1,1 -k2,2n | bedtools merge > w.tmp.bed
        [ -s w.tmp.bed ] && [ -s "$bg" ] || continue
        tot=$(bedtools intersect -a "$bg" -b w.tmp.bed -wo | awk -v t="$tot" '{t+=$4*$NF} END{printf "%.6f", t}')
    done
    printf '%s' "$tot"
}
total() { awk -v c="$3" '(c=="" || $1==c){t+=($3-$2)*$4} END{printf "%.6f", t}' "$1" "$2"; }
pct() { awk -v a="$1" -v b="$2" 'BEGIN{ if (b>0) printf "%.2f", 100*a/b; else printf "NA" }'; }

A5="t1.s.tmp t2.s.tmp"; AU="t3.s.tmp t4.s.tmp"; U5="t5.s.tmp t6.s.tmp"; UU="t7.s.tmp t8.s.tmp"
# unique tracks come from default-mode end-counts: uG at the 5' end, no pad
tss_pct=$(pct "$(wsum $AU "$tss" "$pad")" "$(wsum $A5 "$tss" 0)")
tssu_pct=$(pct "$(wsum $UU "$tss" 0)" "$(wsum $U5 "$tss" 0)")
tssnr_pct=$(pct "$(wsum $AU "$tssnr" "$pad")" "$(wsum $A5 "$tssnr" 0)")
int_pct=$(pct "$(wsum $AU "$internal" "$pad")" "$(wsum $A5 "$internal" 0)")
if [ -n "$mito" ]; then mito_pct=$(pct "$(total $AU "$mito")" "$(total $A5 "$mito")"); else mito_pct=NA; fi
rrna_pct=$(pct "$(wsum $A5 "$rrna" 0)" "$(total $A5 "")")
ratio=$(awk -v a="$tssnr_pct" -v b="$int_pct" 'BEGIN{ if (a!="NA" && b!="NA" && b>0) printf "%.2f", a/b; else printf "NA" }')
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$sample" "$tss_pct" "$tssu_pct" "$tssnr_pct" "$int_pct" "$mito_pct" "$ratio" "$rrna_pct"
rm -f t[1-8].s.tmp w.tmp.bed
