# rnadegradome

Genome-wide mapping of RNA 5′ ends and small RNA-directed cleavage sites from paired
5′-end (5P) and gene-body (BODY) libraries. A reimplementation of nanoPARE
(Schon et al. 2018, *Genome Research* 28:1931–1942) as a modular Nextflow DSL2 pipeline.

> **Status:** early development (v0.1.0dev). Proposed to nf-core as `nf-core/rnadegradome`
> (proposal #175, not yet accepted). The layout follows nf-core conventions so the
> code can move to the nf-core template on acceptance.

![metro map](docs/images/rnadegradome_metro_map.svg)

## Requirements

- Nextflow ≥ 26.04.0 (Java 17+)
- One of: Singularity/Apptainer, Docker, or conda/mamba

## Quick start

```bash
nextflow run . -profile test,singularity --outdir results
nextflow run . -profile singularity --input samplesheet.csv --fasta genome.fa --gff annotation.gff3 --outdir results
```

The genome, the annotation and the small RNA FASTA (`--fasta`, `--gtf` or `--gff`, `--srna_fasta`) can be gzipped (`.gz`).

## Samplesheet

One row per sequencing library (validated against `assets/schema_input.json`):

| Column | Required | Meaning |
|---|---|---|
| `sample` | yes | Biological sample; its 5P and BODY libraries share it |
| `condition` | yes | Replicates of one condition share it (≥ 2 5P libraries needed for replicable features) |
| `library` | yes | `5P` (5′-end library) or `BODY` (gene-body library); every sample needs both |
| `fastq_1`, `fastq_2` | `fastq_1` | Gzipped FASTQ; `fastq_2` only for paired-end |

Example: `assets/samplesheet_test.csv` (nanoPARE test set: 3 flower replicates × 5P + BODY).

## Adapter trimming (`--adapters`)

**This differs from most nf-core pipelines.** nf-core/rnaseq and similar pipelines use Trim Galore or fastp, which detect the adapter automatically and also trim low-quality bases. rnadegradome uses cutadapt with a fixed adapter and no automatic detection, as the original nanoPARE does.

Why: nanoPARE libraries are fragmented by Tn5 (Nextera kit), so the only adapter a read can reach at its 3′ end is a Tn5 adapter (Schon et al. 2018, Table S1). The adapter is known from the protocol, so there is nothing to detect.

| What | Default | Change with |
|---|---|---|
| 3′ adapter | `nextera`: 5P read 1 both Tn5 adapters; BODY read 1 rc(Tn5.2), read 2 rc(Tn5.1) | `--adapters SEQ1,SEQ2` (trimmed from read 1 of every library) |
| Poly-A at the 3′ end | off | `--trim_polya` |
| Minimum read length after trimming | 16 nt | — |
| Quality trimming | none | — |
| 5′ end of reads | never trimmed: in 5P libraries it is the measurement | — |

Set `--adapters` only for libraries made with a different chemistry (fragmentation other than Tn5). Each run uses one adapter setting for all libraries; analyse libraries with different chemistries in separate runs. The cutadapt reports are in `<outdir>/trimming/`; a low "reads with adapters" share is normal when most inserts are longer than the read.

BODY reads are never trimmed at the 5′ end. In some libraries made outside the nanoPARE protocol (e.g. GenXPro), 10–16 % of BODY reads start with adapter sequence; they fail alignment and STAR reports them as "too short". This is intended: they may come from RNA 5′ ends, and in BODY they would be subtracted from the 5P signal at transcription starts.

## Low-complexity filter (`--low_complexity_filter`, off)

Drops low-complexity 5P reads after adapter trimming, with fastp (`--complexity_threshold`, default 30 %: the share of bases that differ from the next base). Off by default, as nanoPARE (`--icomp 0`); BODY reads are never filtered. fastp only filters here: its adapter, quality, length and poly-G trimming are switched off. Reports in `trimming/fastp/` and MultiQC.

This is not nanoPARE's I-complexity, and the paper's `--icomp 0.15` has no equivalent threshold. On the nanoPARE test reads `--icomp 0.15` drops nothing while 0.20 drops 20–62 %, because I-complexity divided by read length falls as reads get longer; fastp's score does not depend on length. At 30 % fastp drops 5–59 reads per test library, mostly poly-A–like reads.

## Alignment settings (`--star_preset`)

| Preset | Mismatches | Intron limit | Use for |
|---|---|---|---|
| `nanopare` (default) | ≤ 2 and ≤ 0.05 per nt | 10,000 | Reference organisms close to the genome assembly; reproduces the original nanoPARE |
| `divergent` | ≤ 4 and ≤ 0.1 per nt | 99.9th percentile of annotated introns, at least 10,000 | Samples that differ from the reference (wild or outbred populations, non-model species) |

With `nanopare`, reads from divergent samples fail STAR's mismatch filter and are lost
(GenXPro honeybee libraries: median 3 mismatches per 74 nt). Check STAR's
"% of reads unmapped: too many mismatches" in MultiQC; if it is high, rerun with
`--star_preset divergent`. Both presets keep 5P reads local (`--alignEndsType Local`,
≥ 90 % of the read aligned) so the cap G stays soft-clipped.

Paired-end 5P libraries are also aligned local. **This differs from nanoPARE**, which aligns every
paired-end library end-to-end: the cap G then becomes a mismatch or makes the read fail, and the
library has no cap signal (no capped features). `--nanopare_compat` keeps the original setting;
degrseq's compat mode accepts single-end input only. BODY libraries stay end-to-end.
Paired-end 5P has so far been checked only on synthetic pairs made from single-end test reads
(cap signal kept with local alignment, lost end-to-end); it has not been run on real paired-end 5P data.

## TSO mask (`--tso_mask_motifs`, required)

5P libraries are made by template switching: an oligo (the TSO) primes the second cDNA strand at the RNA's 5′ end. The TSO can also pair inside a cDNA where the RNA has a G-rich stretch ("strand invasion"); the read then starts just after that stretch and looks like a real 5′ end. The pipeline removes 5P counts at the nucleotide after each such motif in the genome, as nanoPARE does.

The motifs follow from the 3′ end of the TSO used to make the library, not from the genome, so there is no default. Give a CSV with columns `motif,mismatches`:

```csv
motif,mismatches
GGG,0
CAGG,0
ACGGG,1
```

The sheet is checked when the run starts: motifs use A, C, G or T only (either case; an ambiguity code such as `N` or `R` would match nothing, since seqkit runs without `--degenerate`), each motif appears once, and `mismatches` is a whole number below the motif length.

`assets/tso_mask_motifs_nanopare.csv` is nanoPARE's list for its Smart-seq2 TSO (`…GTACrGrG+G`); the test profile uses it. For another kit, ask the provider for the TSO sequence and derive the motifs from its 3′ end. The masked tracks are in `<outdir>/end_graph/masked/`.

`--skip_tso_mask` turns the mask off. Use it only for libraries made without template switching (e.g. adapter-ligation PARE or degradome libraries). Reads trimmed by the sequencing facility still need the mask: strand invasion happens in the cDNA, so the false 5′ ends stay after trimming.

## Cleavage sites (optional)

Give both to switch on small RNA target cleavage (EndCut):

| Parameter | Content |
|---|---|
| `--srna_fasta` | Small RNA sequences (FASTA, plain or gzipped) |
| `--srna_table` | TSV with columns `sRNA` (names as in the FASTA), `class` (`miRNA` or `tasiRNA`), `family` |

Optional annotation: `--srna_precursors`, `--validated_targets`, `--gene_aliases`.
Target sites are predicted with GSTAr (bioconda `gstar`).

Each small RNA is compared with its own shuffled versions (`--n_shuffles`, default 1000). Keep the default for real analyses: with few shuffles many small RNAs have no shuffled site to compare with, get p = 1, and real targets are missed. The `test` profile uses 10 to stay short, so it reports no significant sites; add `--n_shuffles 1000` to see miR173 → TAS1C (AT2G39675) and TAS2 (AT2G39681).

## Plots (`plots/`)

One set per condition; `--skip_plots` turns them off. Results are per 5P library, as in nanoPARE's EndCut: replicates are shown side by side, never summed.

| Plot | Made from | Per |
|---|---|---|
| `<condition>.feature_classes.pdf`: 5′ end features by annotation class, capped vs noncapped (also in MultiQC) | `end_class/<condition>.{capped,noncapped}.classified.bed` | condition |
| `<condition>.cap_fraction.pdf`: uG / 5P per feature, `--min_uug` drawn as a line | same files | condition |
| `<condition>.significant_sites.pdf`: significant sites per small RNA, one bar per replicate (counts per class also in MultiQC) | `cleavage/<sample>.<class>.significant_sites.tsv` | condition |
| `<sample>.<class>.volcano.pdf`: fold change vs adjusted p, significant sites labelled | `cleavage/<sample>.<class>.detected_sites.tsv` | sample and sRNA class |
| `<sample>.<class>.w<window>.ecdf.pdf`: nanoPARE's ECDF plots (fold change, Allen score; real sites against shuffled sRNAs), one page per small RNA | `cleavage/<sample>.<class>.window_tests.tsv`, `cleavage/<sample>.<class>.shuffled_values.tsv.gz` | sample, sRNA class and window |

The last three need `--srna_fasta`.

## Repository layout

| Path | Contents |
|---|---|
| `main.nf` | Entry point; calls the `RNADEGRADOME` workflow |
| `workflows/rnadegradome.nf` | Main workflow; one subworkflow per pipeline section |
| `subworkflows/local/` | Pipeline sections (`PREPARE_GENOME`, `PREPROCESSING`, …) |
| `modules/nf-core/` | Modules installed from nf-core/modules (do not edit by hand) |
| `modules/local/` | Pipeline-specific modules |
| `bin/` | Helper scripts on the task `PATH` |
| `conf/base.config` | Default resources per process label |
| `conf/modules.config` | Per-module arguments (`ext.args`) and publishing paths |
| `conf/test.config` | Small test dataset profile |
| `conf/cambridge.config` | Cambridge CSD3 SLURM profile (no real paths/accounts) |
| `assets/` | Samplesheet schema and example samplesheet |
| `docs/` | Usage, output description, figures |
| `tests/` | nf-test pipeline tests |

## Tests

```bash
nf-test test --profile=+docker
```

Runs the pipeline on the small data set in `tests/data/` (under 3 min) and compares the results with `tests/default.nf.test.snap`.
After an intended change of the results, add `--update-snapshot` and check the differences before committing. The data set is too small to find significant cleavage sites.

## Naming convention (pipeline ↔ Python package)

Custom steps are implemented as subcommands of the `degrseq` Python package.
Each subcommand maps 1:1 to an nf-core module and a process name:

| Subcommand | Module folder | Process |
|---|---|---|
| `degrseq end-counts` | `modules/nf-core/degrseq/endcounts/` | `DEGRSEQ_ENDCOUNTS` |
| `degrseq scale-factor` | `modules/nf-core/degrseq/scalefactor/` | `DEGRSEQ_SCALEFACTOR` |
| `degrseq kde-peaks` | `modules/nf-core/degrseq/kdepeaks/` | `DEGRSEQ_KDEPEAKS` |
| `degrseq cap-class` | `modules/nf-core/degrseq/capclass/` | `DEGRSEQ_CAPCLASS` |
| `degrseq srna-shuffle` | `modules/nf-core/degrseq/srnashuffle/` | `DEGRSEQ_SRNASHUFFLE` |
| `degrseq cleavage-stats` | `modules/nf-core/degrseq/cleavagestats/` | `DEGRSEQ_CLEAVAGESTATS` |

Rule: subcommand uses hyphens, module folder drops them (nf-core naming), process is `DEGRSEQ_` plus the folder name in upper case.

## Citation

Schon MA, Kellner MJ, Plotnikova A, Hofmann F, Nodine MD (2018). NanoPARE: parallel
analysis of RNA 5′ ends from low-input RNA. *Genome Research* 28:1931–1942.
doi:10.1101/gr.239202.118
