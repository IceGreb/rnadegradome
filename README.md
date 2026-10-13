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
| `library` | yes | `5P` (5′-end library) or `BODY` (gene-body library, optional per sample) |
| `fastq_1`, `fastq_2` | `fastq_1` | Gzipped FASTQ; `fastq_2` only for paired-end |
| `adapters` | no | `nextera`, `truseq` or 3′ adapter sequences; default `--adapters` |
| `tso_seq` | no | Template-switching oligo; default `--tso_seq` (nanoPARE TSO) |
| `read_starts_after_tso` | no | `true` for nanoPARE chemistry, `false` if read 1 contains the TSO bases; default `--read_starts_after_tso` |

Example: `assets/samplesheet_test.csv` (nanoPARE test set: 3 flower replicates × 5P + BODY).

## Repository layout

| Path | Contents |
|---|---|
| `main.nf` | Entry point; calls the `RNADEGRADOME` workflow |
| `workflows/rnadegradome.nf` | Main workflow; one subworkflow per pipeline section |
| `subworkflows/local/` | Pipeline sections (`PREPARE_GENOME`, `PREPROCESSING`, …) |
| `modules/nf-core/` | Modules installed from nf-core/modules (do not edit by hand) |
| `modules/local/` | Pipeline-specific modules; one per `rnadegradome-tools` subcommand |
| `bin/` | Helper scripts on the task `PATH` |
| `conf/base.config` | Default resources per process label |
| `conf/modules.config` | Per-module arguments (`ext.args`) and publishing paths |
| `conf/test.config` | Small test dataset profile |
| `conf/cambridge.config` | Cambridge CSD3 SLURM profile (no real paths/accounts) |
| `assets/` | Samplesheet schema and example samplesheet |
| `docs/` | Usage, output description, figures |
| `tests/` | nf-test pipeline tests |

## Naming convention (pipeline ↔ Python package)

Custom steps are implemented as subcommands of the `rnadegradome-tools` Python package.
Each subcommand maps 1:1 to a local module and a process name:

| Subcommand | Module folder | Process |
|---|---|---|
| `rnadegradome-tools end-counts` | `modules/local/end_counts/` | `END_COUNTS` |

Rule: subcommand uses hyphens, module folder uses underscores, process is upper case.

## Citation

Schon MA, Kellner MJ, Plotnikova A, Hofmann F, Nodine MD (2018). NanoPARE: parallel
analysis of RNA 5′ ends from low-input RNA. *Genome Research* 28:1931–1942.
doi:10.1101/gr.239202.118
