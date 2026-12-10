#!/usr/bin/env bash
# Replicable 5' end regions of one condition (DL-083): features of >= 2 distinct replicates.
# usage: replicable_regions.sh <group> <features.bed>... [--nanopare_compat] ; sample name = file name before the first '.'
set -euo pipefail
group=$1; shift
compat=0; files=()
for a in "$@"; do
    case $a in
        --nanopare_compat) compat=1 ;;
        --*) echo "replicable_regions.sh: unknown option $a" >&2; exit 1 ;;
        *) files+=("$a") ;;
    esac
done
export LC_ALL=C
for f in "${files[@]}"; do
    s=$(basename "$f"); s=${s%%.*}
    awk -v s="$s" 'BEGIN{FS=OFS="\t"}{print $1,$2,$3,$4,$5,$6,s}' "$f"
done | bedtools sort -i - > pooled.tmp.bed
if [ "$compat" = 1 ]; then
    # counts merged features, not replicates (known issue 51)
    bedtools merge -i pooled.tmp.bed -s -d 0 -c 6,5 -o distinct,count | awk '$5>1'
else
    bedtools merge -i pooled.tmp.bed -s -d 0 -c 6,7 -o distinct,count_distinct | awk '$5>=2'
fi | awk -v g="$group" 'BEGIN{FS=OFS="\t"}{print $1,$2,$3,g"."NR,$5,$4}' > "$group.replicable.bed"
rm -f pooled.tmp.bed
