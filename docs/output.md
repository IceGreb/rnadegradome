# nf-core/rnadegradome: Output

## Introduction

This document describes the output produced by the pipeline. Most of the plots are taken from the MultiQC report, which summarises results at the end of the pipeline.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory. `<lib>` is a library (`<sample>_<library>`, e.g. `flower_1_5P`), `<condition>` a condition from the samplesheet, `<class>` a small RNA class (`miRNA`, `tasiRNA`).

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- [Reference files](#reference-files) - Index, transcriptome, annotation classes, TSO mask (with `--save_reference`)
- [Read QC and trimming](#read-qc-and-trimming) - FastQC before and after trimming, cutadapt
- [Alignment](#alignment) - STAR logs and sorted BAM files
- [5′ end counts](#5-end-counts) - 5′ end and untemplated-G counts per library
- [Feature calling](#feature-calling) - TSO-masked tracks, BODY scale factors, 5′ end features per library
- [Classification](#classification) - Replicable, capped and noncapped features per condition
- [Cap masking](#cap-masking) - Dominant isoforms and transcript-coordinate tracks
- [Cleavage sites](#cleavage-sites) - Small RNA target sites and statistics (with `--srna_fasta`)
- [Plots](#plots) - Results plots per condition and library
- [Library QC](#library-qc) - Cap fraction per 5P library
- [MultiQC](#multiqc) - Aggregate report describing results and QC from the whole pipeline
- [Pipeline information](#pipeline-information) - Report metrics generated during the workflow execution

### Reference files

<details markdown="1">
<summary>Output files</summary>

- `genome/` (only with `--save_reference`)
  - `index/star/`: STAR index.
  - `genome.fasta.fai`, `genome.fasta.sizes`: FASTA index and chromosome sizes.
  - `genome.tso_mask.bed`: genome positions after each TSO motif (strand invasion), removed from the 5P counts.
  - `annotation.normalised.gtf`: the annotation normalised by gffread.
  - `annotation.transcriptome.fasta`: transcript sequences, the targets for cleavage-site prediction.
  - `annotation.gene_regions.bed`: gene regions used for the BODY scale factor.
  - `annotation.class.{single_exon_genes,terminal_exons_by_gene,exons_by_gene}.bed`: annotation classes used to classify features.

</details>

### Read QC and trimming

<details markdown="1">
<summary>Output files</summary>

- `fastqc/raw/`, `fastqc/trimmed/`: FastQC reports (`<lib>_raw_fastqc.{html,zip}`, `<lib>_trimmed_fastqc.{html,zip}`); skipped with `--skip_fastqc`.
- `trimming/`: `<lib>.cutadapt.log`; `trimming/fastp/` with `--low_complexity_filter`.

</details>

[FastQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/) gives general quality metrics about the sequenced reads. [cutadapt](https://cutadapt.readthedocs.io/) removes the library adapter from the 3′ end of the reads; the 5′ end is never trimmed. See the [usage documentation](usage.md#adapter-trimming---adapters).

### Alignment

<details markdown="1">
<summary>Output files</summary>

- `star/`: `<lib>.Log.final.out`, `<lib>.Log.out`, `<lib>.Log.progress.out`, `<lib>.ReadsPerGene.out.tab`, `<lib>.SJ.out.tab`.
- `alignment/`: `<lib>.bam` and `<lib>.bam.bai`, coordinate-sorted (UMI-deduplicated with `--with_umi`).

</details>

### 5′ end counts

<details markdown="1">
<summary>Output files</summary>

- `end_counts/`
  - `<lib>.ends.{plus,minus}.bedgraph`: read 5′ end counts per strand.
  - `<lib>.cap.{plus,minus}.bedgraph` (5P only): counts of reads with an untemplated G at the 5′ end, the cap signal.
  - `<lib>.end-counts.stats.json`: read counts per filter step.

</details>

### Feature calling

<details markdown="1">
<summary>Output files</summary>

- `end_graph/masked/`: 5P and untemplated-G counts after the TSO mask (`<lib>.{5P,uG}.{plus,minus}_mask.bed`, bedgraph columns).
- `end_graph/scale_factor/`: `<lib>.scale_factor.txt`, the factor applied to the BODY signal before it is subtracted from 5P, and its stats file.
- `end_graph/features/`: `<lib>.end_features.bed`, 5′ end features from subtractive kernel density peaks, and its stats file.

</details>

### Classification

<details markdown="1">
<summary>Output files</summary>

- `end_class/`
  - `<condition>.replicable.bed`: regions where features of at least two replicates overlap.
  - `<condition>.peaks.bed`: replicable regions trimmed to the nucleotides with signal; column 5 holds the peak offset.
  - `<condition>.5P_features.bed`: all classified features, capped and noncapped.
  - `<condition>.{plus,minus}.bedgraph`, `<condition>.uG.{plus,minus}.bedgraph`: replicate-summed 5P and untemplated-G signal.
  - `<condition>.capped.bed`, `<condition>.noncapped.bed`: features split by their share of untemplated-G reads (`--min_uug`).
  - `<condition>.{capped,noncapped}.classified.bed` and `.counts.tsv`: features by annotation class (single-exon gene, 5′-terminal exon, other exon, upstream, intron, antisense, no gene).
  - `<condition>.cap-class.stats.json`.

</details>

### Cap masking

<details markdown="1">
<summary>Output files</summary>

- `end_mask/`
  - `<condition>.dominant_isoforms.tsv` and `.stats.tsv`: the most expressed isoform of each gene.
  - `<lib>.transcript.capmasked.bedgraph`: 5P signal in transcript coordinates of the dominant isoforms, with capped features masked; input to the cleavage-site tests.

</details>

### Cleavage sites

<details markdown="1">
<summary>Output files</summary>

- `cleavage/` (only with `--srna_fasta`)
  - `<lib>.<class>.significant_sites.tsv`: significant cleavage sites (`--fc_min`, `--padj_max`).
  - `<lib>.<class>.detected_sites.tsv`: all predicted sites with a 5P signal, with statistics.
  - `<lib>.<class>.window_tests.tsv`, `<lib>.<class>.shuffled_values.tsv.gz`: per-window tests and the shuffled-sRNA null values.
  - `<lib>.cleavage-stats.stats.json`.
  - `gstar/`: GSTAr predicted sites (transcript coordinates) per GSTAr job: real (`srna.pred_sites.bed`, or `srna.<n>.pred_sites.bed` when split) and shuffled (`srna.shuffled.<n>.pred_sites.bed`; `srna.testable.shuffled.<n>.pred_sites.bed` with `--gstar_targets windows`) small RNAs.
  - `targets/` (`--gstar_targets windows`): `cleavage_targets.windows.bed`, the windows GSTAr searched, and `cleavage_targets.windows_stats.tsv` (transcripts, windows, nucleotides, margin).
  - `srna_shuffle/`: stats of the small RNA shuffling.
  - `windows/`: sites per window for real and shuffled small RNAs.

</details>

### Plots

<details markdown="1">
<summary>Output files</summary>

- `plots/`: PDFs per condition and per library (skipped with `--skip_plots`), and the MultiQC tables `feature_classes_mqc.tsv`, `significant_sites_mqc.tsv`.

</details>

One set per condition; `--skip_plots` turns them off. Results are per 5P library, as in nanoPARE's EndCut: replicates are shown side by side, never summed.

| Plot                                                                                                                                               | Made from                                                                                        | Per                           |
| -------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------ | ----------------------------- |
| `<condition>.feature_classes.pdf`: 5′ end features by annotation class, capped vs noncapped (also in MultiQC)                                      | `end_class/<condition>.{capped,noncapped}.classified.bed`                                        | condition                     |
| `<condition>.cap_fraction.pdf`: uG / 5P per feature, `--min_uug` drawn as a line                                                                   | same files                                                                                       | condition                     |
| `<condition>.significant_sites.pdf`: significant sites per small RNA, one bar per replicate (counts per class also in MultiQC)                     | `cleavage/<sample>.<class>.significant_sites.tsv`                                                | condition                     |
| `<sample>.<class>.volcano.pdf`: fold change vs adjusted p, significant sites labelled                                                              | `cleavage/<sample>.<class>.detected_sites.tsv`                                                   | sample and sRNA class         |
| `<sample>.<class>.w<window>.ecdf.pdf`: nanoPARE's ECDF plots (fold change, Allen score; real sites against shuffled sRNAs), one page per small RNA | `cleavage/<sample>.<class>.window_tests.tsv`, `cleavage/<sample>.<class>.shuffled_values.tsv.gz` | sample, sRNA class and window |

The last three need `--srna_fasta`.

### Library QC

<details markdown="1">
<summary>Output files</summary>

- `qc/cap_fraction_mqc.tsv`: cap fraction per 5P library (untemplated-G share at annotated starts against internal positions), also in MultiQC; skipped with `--skip_cap_qc`.

</details>

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

Results generated by MultiQC collate pipeline QC from supported tools e.g. FastQC. The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `nf_core_rnadegradome_software_mqc_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
