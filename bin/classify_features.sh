#!/usr/bin/env bash
# Annotation class of each 5' end feature, joined onto the cap-class split (DL-081).
# usage: classify_features.sh <peaks.bed> <capped.bed> <noncapped.bed> <single_exon_genes.bed> <terminal_exons.bed> <exons_by_gene.bed> <group> [--upstream <nt>] [--nanopare_compat]
# Scores: S 7 single-exon gene, P 6 5'-terminal exon, D 5 other exon, U 4 <= upstream nt (default 500) before a 5'-terminal exon,
#         I 3 intron, A 2 antisense exon, IA 1 antisense intron, N 0 none; highest per feature.
set -euo pipefail
peaks=$1; capped=$2; noncapped=$3; single=$4; terminal=$5; exons=$6; group=$7; shift 7
up=500
compat=0
while [ $# -gt 0 ]; do
    case $1 in
        --nanopare_compat) compat=1 ;;
        --upstream) up=$2; shift ;;
        *) echo "classify_features.sh: unknown option $1" >&2; exit 1 ;;
    esac
    shift
done
export LC_ALL=C
# 1-nt peak per feature; feature start, end, peak kept in columns 7-9
awk 'BEGIN{FS=OFS="\t"}{print $1,$2+$5,$2+$5+1,$4,$5,$6,$2,$3,$5}' "$peaks" | bedtools sort > pk.tmp.bed
# row: chrom, feature start, end, name, peak, strand, gene, value, score
hit()  { awk -v sc="$1" -v col="$2" 'BEGIN{FS=OFS="\t"} $NF==0{print $1,$7,$8,$4,$9,$6,$13,$col,sc}'; }
miss() { awk -v sc="$1" 'BEGIN{FS=OFS="\t"} $NF!=0{print $1,$7,$8,$4,$9,$6,$13,$16,sc}'; }
bedtools closest -s -id -D b -t first -a pk.tmp.bed -b "$single" | hit 7 14 > S.tmp.bed
bedtools closest -s -id -D b -t first -a pk.tmp.bed -b "$terminal" > term.tmp.bed
hit 6 14 < term.tmp.bed > P.tmp.bed
# no hit: bedtools prints gene "." and distance -1; not a gene (known issue 55, DL-103; compat keeps it)
awk -v up="$up" -v c="$compat" 'BEGIN{FS=OFS="\t"} $NF!=0 && $16>=-up && (c==1 || $13!="."){print $1,$7,$8,$4,$9,$6,$13,$16,4}' term.tmp.bed > U.tmp.bed
bedtools closest -s -id -D b -t first -a pk.tmp.bed -b "$exons" > down.tmp.bed
hit 5 16 < down.tmp.bed | bedtools intersect -v -wa -a - -b P.tmp.bed > D.tmp.bed
miss 0 < down.tmp.bed | bedtools intersect -v -wa -a - -b U.tmp.bed | bedtools sort > ds.tmp.bed
bedtools closest -s -iu -D b -t first -a pk.tmp.bed -b "$exons" | miss 0 | bedtools intersect -v -wa -a - -b U.tmp.bed | bedtools sort > us.tmp.bed
# intron: nearest exon upstream and downstream belong to the same (real) gene
bedtools closest -a us.tmp.bed -b ds.tmp.bed | awk -v c="$compat" 'BEGIN{FS=OFS="\t"} $18==0 && $7==$16 && (c==1 || $7!="."){print $1,$2,$3,$4,$5,$6,$7,$17,3}' > I.tmp.bed
cat P.tmp.bed U.tmp.bed D.tmp.bed I.tmp.bed | bedtools sort > sense.tmp.bed
bedtools intersect -v -s -wa -a pk.tmp.bed -b sense.tmp.bed | bedtools sort > rest.tmp.bed
bedtools closest -S -id -D b -t first -a rest.tmp.bed -b "$exons" > anti.tmp.bed
hit 2 16 < anti.tmp.bed | bedtools sort > A.tmp.bed
miss 0 < anti.tmp.bed | bedtools sort > aus.tmp.bed
bedtools closest -S -iu -D b -t first -a rest.tmp.bed -b "$exons" | miss 0 | bedtools sort > ads.tmp.bed
bedtools closest -a aus.tmp.bed -b ads.tmp.bed | awk -v c="$compat" 'BEGIN{FS=OFS="\t"} $18==0 && $7==$16 && (c==1 || $7!="."){print $1,$2,$3,$4,$5,$6,$7,$17,1}' > IA.tmp.bed
awk 'BEGIN{FS=OFS="\t"}{print $1,$2,$3,$4,$5,$6,".",".",0}' "$peaks" > N.tmp.bed
# best score per feature (chrom, start, end, strand); first row wins ties, in the order S P U D I A IA N
cat S.tmp.bed P.tmp.bed U.tmp.bed D.tmp.bed I.tmp.bed A.tmp.bed IA.tmp.bed N.tmp.bed \
    | awk -v c="$compat" 'BEGIN{FS=OFS="\t"; split("N IA A I U D P S",L," ")}
        {k=$1 FS $2 FS ($3+(c==1)) FS $6; if(!(k in best) || $9>best[k]){best[k]=$9; lab[k]=$7 FS $8 FS L[$9+1]}}
        END{for(k in lab) print k, lab[k]}' > labels.tmp.tsv
for kind in capped noncapped; do
    f=$([ "$kind" = capped ] && echo "$capped" || echo "$noncapped")
    awk 'BEGIN{FS=OFS="\t"} NR==FNR{lab[$1 FS $2 FS $3 FS $4]=$5 FS $6 FS $7; next}
        {k=$1 FS $2 FS $3 FS $6; split((k in lab)?lab[k]:". . N",v,/[\t ]/); print $1,$2,$3,$4,$5,$6,v[1],v[2],v[3],$10}' labels.tmp.tsv "$f" \
        | sort -T . -t$'\t' -k1,1 -k2,2n -s | awk -v n="$kind" 'BEGIN{FS=OFS="\t"}{$4="5P."n"."NR; print}' > "$group.$kind.classified.bed"
done
cat "$group.capped.classified.bed" "$group.noncapped.classified.bed" | sort -T . -t$'\t' -k1,1 -k2,2n -s > "$group.5P_features.bed"
rm -f ./*.tmp.*
