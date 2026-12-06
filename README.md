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

## Cleavage sites (optional)

Give both to switch on small RNA target cleavage (EndCut):

| Parameter | Content |
|---|---|
| `--srna_fasta` | Small RNA sequences (FASTA) |
| `--srna_table` | TSV with columns `sRNA` (names as in the FASTA), `class` (`miRNA` or `tasiRNA`), `family` |

Optional annotation: `--srna_precursors`, `--validated_targets`, `--gene_aliases`.
Target sites are predicted with GSTAr (bioconda `gstar`).

## Repository layout

| Path | Contents |
|---|---|
| `main.nf` | Entry point; calls the `RNADEGRADOME` workflow |
| `workflows/rnadegradome.nf` | Main workflow; one subworkflow per pipeline section |
| `subworkflows/local/` | Pipeline sections (`PREPARE_GENOME`, `PREPROCESSING`, …) |
| `modules/nf-core/` | Modules installed from nf-core/modules (do not edit by hand) |
| `modules/local/` | Pipeline-specific modules; one per `degrseq` subcommand |
| `bin/` | Helper scripts on the task `PATH` |
| `conf/base.config` | Default resources per process label |
| `conf/modules.config` | Per-module arguments (`ext.args`) and publishing paths |
| `conf/test.config` | Small test dataset profile |
| `conf/cambridge.config` | Cambridge CSD3 SLURM profile (no real paths/accounts) |
| `assets/` | Samplesheet schema and example samplesheet |
| `docs/` | Usage, output description, figures |
| `tests/` | nf-test pipeline tests |

## Naming convention (pipeline ↔ Python package)

Custom steps are implemented as subcommands of the `degrseq` Python package.
Each subcommand maps 1:1 to a local module and a process name:

| Subcommand | Module folder | Process |
|---|---|---|
| `degrseq end-counts` | `modules/local/end_counts/` | `END_COUNTS` |

Rule: subcommand uses hyphens, module folder uses underscores, process is upper case.

## Citation

Schon MA, Kellner MJ, Plotnikova A, Hofmann F, Nodine MD (2018). NanoPARE: parallel
analysis of RNA 5′ ends from low-input RNA. *Genome Research* 28:1931–1942.
doi:10.1101/gr.239202.118
