# nf-core/rnadegradome: Usage

## :warning: Please read this documentation on the nf-core website: [https://nf-co.re/rnadegradome/usage](https://nf-co.re/rnadegradome/usage)

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

nf-core/rnadegradome needs, for each biological sample, a 5′-end (5P) library and a gene-body (BODY) library, a genome FASTA and a GTF or GFF annotation. The genome, the annotation and the small RNA FASTA (`--fasta`, `--gtf` or `--gff`, `--srna_fasta`) can be gzipped (`.gz`). Several settings below differ from other nf-core pipelines because they follow the nanoPARE protocol; read them before the first run on your own data.

## Samplesheet input

You will need to create a samplesheet with one row per sequencing library before running the pipeline. It is a comma-separated file with a header row, validated against `assets/schema_input.json` when the run starts.

```bash
--input '[path to samplesheet file]'
```

| Column               | Required  | Meaning                                                                                |
| -------------------- | --------- | -------------------------------------------------------------------------------------- |
| `sample`             | yes       | Biological sample; its 5P and BODY libraries share it                                  |
| `condition`          | yes       | Replicates of one condition share it (≥ 2 5P libraries needed for replicable features) |
| `library`            | yes       | `5P` (5′-end library) or `BODY` (gene-body library); every sample needs both           |
| `fastq_1`, `fastq_2` | `fastq_1` | Gzipped FASTQ; `fastq_2` only for paired-end                                           |

Library names in the outputs are `<sample>_<library>` (e.g. `flower_1_5P`). Single-end and paired-end libraries can be mixed. Each `sample` + `library` pair appears once: merge re-sequenced runs of one library before the pipeline.

```csv title="samplesheet.csv"
sample,condition,library,fastq_1,fastq_2
flower_1,flower,5P,/path/to/fastq/files/flower_1_5P.fastq.gz,
flower_1,flower,BODY,/path/to/fastq/files/flower_1_BODY.fastq.gz,
flower_2,flower,5P,/path/to/fastq/files/flower_2_5P.fastq.gz,
flower_2,flower,BODY,/path/to/fastq/files/flower_2_BODY.fastq.gz,
```

An [example samplesheet](../assets/samplesheet.csv) is provided with the pipeline; the `test` profile uses `assets/samplesheet_test.csv` (nanoPARE test set: 3 flower replicates × 5P + BODY).

## Pipeline-specific settings

### Adapter trimming (`--adapters`)

**This differs from most nf-core pipelines.** nf-core/rnaseq and similar pipelines use Trim Galore or fastp, which detect the adapter automatically and also trim low-quality bases. rnadegradome uses cutadapt with a fixed adapter and no automatic detection, as the original nanoPARE does.

Why: nanoPARE libraries are fragmented by Tn5 (Nextera kit), so the only adapter a read can reach at its 3′ end is a Tn5 adapter (Schon et al. 2018, Table S1). The adapter is known from the protocol, so there is nothing to detect.

| What                               | Default                                                                         | Change with                                                   |
| ---------------------------------- | ------------------------------------------------------------------------------- | ------------------------------------------------------------- |
| 3′ adapter                         | `nextera`: 5P read 1 both Tn5 adapters; BODY read 1 rc(Tn5.2), read 2 rc(Tn5.1) | `--adapters SEQ1,SEQ2` (trimmed from read 1 of every library) |
| Poly-A at the 3′ end               | off                                                                             | `--trim_polya`                                                |
| Minimum read length after trimming | 16 nt                                                                           | —                                                             |
| Quality trimming                   | none                                                                            | —                                                             |
| 5′ end of reads                    | never trimmed: in 5P libraries it is the measurement                            | —                                                             |

Set `--adapters` only for libraries made with a different chemistry (fragmentation other than Tn5). Each run uses one adapter setting for all libraries; analyse libraries with different chemistries in separate runs. The cutadapt reports are in `<outdir>/trimming/`; a low "reads with adapters" share is normal when most inserts are longer than the read.

BODY reads are never trimmed at the 5′ end. In some libraries made outside the nanoPARE protocol (e.g. GenXPro), 10–16 % of BODY reads start with adapter sequence; they fail alignment and STAR reports them as "too short". This is intended: they may come from RNA 5′ ends, and in BODY they would be subtracted from the 5P signal at transcription starts.

### Low-complexity filter (`--low_complexity_filter`, off)

Drops low-complexity 5P reads after adapter trimming, with fastp (`--complexity_threshold`, default 30 %: the share of bases that differ from the next base). Off by default, as nanoPARE (`--icomp 0`); BODY reads are never filtered. fastp only filters here: its adapter, quality, length and poly-G trimming are switched off. Reports in `trimming/fastp/` and MultiQC.

This is not nanoPARE's I-complexity, and the paper's `--icomp 0.15` has no equivalent threshold. On the nanoPARE test reads `--icomp 0.15` drops nothing while 0.20 drops 20–62 %, because I-complexity divided by read length falls as reads get longer; fastp's score does not depend on length. At 30 % fastp drops 5–59 reads per test library, mostly poly-A–like reads.

### Alignment settings (`--star_preset`)

| Preset               | Mismatches            | Intron limit                                            | Use for                                                                                 |
| -------------------- | --------------------- | ------------------------------------------------------- | --------------------------------------------------------------------------------------- |
| `nanopare` (default) | ≤ 2 and ≤ 0.05 per nt | 10,000                                                  | Reference organisms close to the genome assembly; reproduces the original nanoPARE      |
| `divergent`          | ≤ 4 and ≤ 0.1 per nt  | 99.9th percentile of annotated introns, at least 10,000 | Samples that differ from the reference (wild or outbred populations, non-model species) |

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

### TSO mask (`--tso_mask_motifs`, required)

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

### Cleavage sites (optional)

Give both to switch on small RNA target cleavage (EndCut):

| Parameter      | Content                                                                                   |
| -------------- | ----------------------------------------------------------------------------------------- |
| `--srna_fasta` | Small RNA sequences (FASTA, plain or gzipped)                                             |
| `--srna_table` | TSV with columns `sRNA` (names as in the FASTA), `class` (`miRNA` or `tasiRNA`), `family` |

Optional annotation: `--srna_precursors`, `--validated_targets`, `--gene_aliases`.
Target sites are predicted with GSTAr (bioconda `gstar`).

**Search order (`--gstar_targets`).** GSTAr is by far the most expensive step: about 0.9 s per small RNA per Mb of target sequence, for the real set and for every shuffled set. A predicted site only counts if it carries 5P reads, so by default (`windows`) the pipeline first builds transcript windows of ±`--cleavage_window_margin` nt (default 35) around every position with reads in any sample, and GSTAr searches only those. Only small RNAs with at least one real site carrying reads (in any sample, either window) are shuffled into the GSTAr search; the others cannot give a significant site. On honeybee data (6 samples, 575 small RNAs, 100 shuffles) this gave the same window tables and statistics as the whole-transcriptome search, for 1/44 of the GSTAr CPU time. `--gstar_targets transcriptome` (and `--nanopare_compat`) keeps nanoPARE's order: every set against the whole transcriptome. The margin must exceed how far a duplex reaches from its slice site (about the small RNA length); a smaller margin loses sites without an error.

**Job size (`--gstar_chunk_size`, default 500).** The real set and the shuffled sets are split into GSTAr jobs of this many queries. Keep one job within its time limit (4 h, 8 h on retry): queries × 0.9 s × Mb of targets (windows: the `window_nt` value in `cleavage/targets/cleavage_targets.windows_stats.tsv`).

Each small RNA is compared with its own shuffled versions (`--n_shuffles`, default 1000). Keep the default for real analyses: with few shuffles many small RNAs have no shuffled site to compare with, get p = 1, and real targets are missed. The `test` profile uses 10 to stay short, so it reports no significant sites; add `--n_shuffles 1000` to see miR173 → TAS1C (AT2G39675) and TAS2 (AT2G39681).

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run nf-core/rnadegradome --input ./samplesheet.csv --fasta genome.fa --gff annotation.gff3 --tso_mask_motifs tso_motifs.csv --outdir ./results -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run nf-core/rnadegradome -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
fasta: 'genome.fa'
gff: 'annotation.gff3'
tso_mask_motifs: 'tso_motifs.csv'
outdir: './results/'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull nf-core/rnadegradome
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [nf-core/rnadegradome releases page](https://github.com/nf-core/rnadegradome/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow `24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
