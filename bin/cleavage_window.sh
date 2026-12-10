#!/usr/bin/env bash
# EndCut step 1 (DL-027, DL-050): reads at each predicted slice site and the highest flank within <window> nt, in RPM.
# usage: cleavage_window.sh <transcript.capmasked.bedgraph> <pred_sites.bed> <window> <out.tsv> [--nanopare_compat]
# pred_sites.bed: transcript, site, site + 1, sRNA, Allen score. Sites without reads are not reported.
set -euo pipefail
bg=$1; sites=$2; win=$3; out=$4; shift 4
compat=0
while [ $# -gt 0 ]; do
    case $1 in
        --nanopare_compat) compat=1 ;;
        *) echo "cleavage_window.sh: unknown option $1" >&2; exit 1 ;;
    esac
    shift
done
export LC_ALL=C
# RPM over the sum of column 4 per row (per-nt rows in default make this the read total, DL-092)
# compat: total kept to 6 significant digits, as the original's awk print (known issue 56)
fmt=$([ "$compat" = 1 ] && echo '%.6g' || echo '%.17g')
total=$(awk -v f="$fmt" '{s+=$4} END{printf f, s}' "$bg")
awk -v t="$total" 'BEGIN{OFS="\t"}{print $1,$2,$3,$4,$4/(t/1000000)}' "$bg" > norm.tmp.bg
bedtools intersect -wa -wb -a "$sites" -b norm.tmp.bg | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$4,$5,$9,$10}' | sort -T . -k1,1 -k2,2n > hits.tmp.bed
# upstream flank [max(0, site - W), site - 1); compat: [0, site) near the transcript start (known issue 32, DL-098)
awk -v w="$win" -v c="$compat" 'BEGIN{OFS="\t"}{s=$2-w; e=$3-2; if(s<=0){s=0; if(c==1) e=$3-1} print $1,s,e,NR}' hits.tmp.bed > up.tmp.bed
awk -v w="$win" 'BEGIN{OFS="\t"}{print $1,$2+2,$3+w}' hits.tmp.bed > down.tmp.bed
# empty up-flank (site 0 or 1) has max 0
awk '$3>$2' up.tmp.bed | bedtools map -a - -b norm.tmp.bg -c 5 -o max -null 0 > upmap.tmp
awk 'BEGIN{FS="\t"} NR==FNR{m[$4]=$5; next}{print (FNR in m)?m[FNR]:0}' upmap.tmp hits.tmp.bed > upmax.tmp
bedtools map -a down.tmp.bed -b norm.tmp.bg -c 5 -o max -null 0 | cut -f4 > downmax.tmp
{
    printf 'sRNA\tTranscript\tSlice.site\tAllenScore\tflankMax.rpm\tslice.site.rpm\tslice.site.hit.norm\n'
    paste hits.tmp.bed upmax.tmp downmax.tmp \
        | awk 'BEGIN{OFS="\t"}{f=($8>$9)?$8:$9; print $4,$1,$2,$5,f,$7,$6}' \
        | sort -T . -k1,1 -n -f -k2,2
} > "$out"
rm -f ./*.tmp*
