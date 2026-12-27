#!/usr/bin/env bash
# GSTAr targets for the degradome-first order: +-<margin> nt around every transcript position with reads in any sample, merged.
# usage: cleavage_targets.sh <margin> <transcriptome.fa> <out prefix> <bedgraph> [<bedgraph> ...]
# out: <prefix>.windows.fa (names <transcript>:<start>-<end>, 0-based start), <prefix>.windows.bed, <prefix>.windows_stats.tsv
set -euo pipefail
margin=$1; fa=$2; out=$3; shift 3
export LC_ALL=C
awk '/^>/{if(n!="")print n "\t" l; n=substr($1,2); l=0; next}{l+=length($0)}END{if(n!="")print n "\t" l}' "$fa" > transcripts.tmp.genome
awk 'BEGIN{OFS="\t"} NR==FNR{g[$1]; next} ($1 in g) && $4 > 0 {print $1,$2,$3}' transcripts.tmp.genome "$@" > signal.tmp.bed
bedtools slop -b "$margin" -i signal.tmp.bed -g transcripts.tmp.genome | sort -T . -k1,1 -k2,2n | bedtools merge -i stdin > "$out.windows.bed"
# own copy: getfasta writes its index next to the FASTA
cp "$fa" transcripts.tmp.fa
bedtools getfasta -fi transcripts.tmp.fa -bed "$out.windows.bed" -fo "$out.windows.fa"
{
    printf 'transcripts\t%s\n' "$(wc -l < transcripts.tmp.genome)"
    printf 'transcriptome_nt\t%s\n' "$(awk '{s+=$2} END{print s+0}' transcripts.tmp.genome)"
    printf 'windows\t%s\n' "$(wc -l < "$out.windows.bed")"
    printf 'window_transcripts\t%s\n' "$(cut -f1 "$out.windows.bed" | sort -u | wc -l)"
    printf 'window_nt\t%s\n' "$(awk '{s+=$3-$2} END{print s+0}' "$out.windows.bed")"
    printf 'margin\t%s\n' "$margin"
} > "$out.windows_stats.tsv"
rm -f ./*.tmp*
