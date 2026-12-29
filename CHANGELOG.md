# nf-core/rnadegradome: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0dev - [unreleased]

Initial release of nf-core/rnadegradome, created with the [nf-core](https://nf-co.re/) template.

### Fixed (29/12)

- `GENE_REGIONS` wrote a region starting at -1 for a transcript starting at chromosome position 1 (honeybee: the first mitochondrial tRNA and one scaffold rRNA), and `degrseq scale-factor` stopped on it. Zero-length flank rows are no longer passed to `bedtools merge`, which widened them by 1 nt; with `--scale_factor_buffer 0` this had made every gene region 1 nt wider on each side. With the default buffer (100) only regions at a chromosome start change.

### Changed (27/12)

- Cleavage: GSTAr runs after cap masking, by default on windows of ±`--cleavage_window_margin` nt (35) around reads in any sample, and only small RNAs with a real site carrying reads get their shuffles searched (`--gstar_targets windows`). Same results as the whole-transcriptome search on honeybee data (575 small RNAs, 6 samples; 26/12), for 1/44 of the GSTAr CPU time. `--gstar_targets transcriptome` and `--nanopare_compat` keep nanoPARE's order. New local module `CLEAVAGE_TARGETS`, nf-core `seqkit/grep`, `assets/awk/testable_shuffle_ids.awk`; `gstar_to_bed.awk` maps window coordinates back (`-v windows=1`).
- The real small RNA set is split into GSTAr jobs too (`--gstar_chunk_size`, default 500, was 1000 for shuffled sets only): one job for 16,000 small RNAs would have run for ~400 h.

### Changed (24/12)

- Moved onto the nf-core template (tools 4.2.2; `TEMPLATE` branch for template syncs; iGenomes and GPU features skipped). `main.nf` runs `PIPELINE_INITIALISATION`, the workflow, then `PIPELINE_COMPLETION`; parameter checks and samplesheet / TSO sheet parsing moved to `subworkflows/local/utils_nfcore_rnadegradome_pipeline`. The analysis steps and outputs are unchanged.
- New generic parameters from the template: `--help`, `--help_full`, `--show_hidden`, `--email`, `--email_on_fail`, `--plaintext_email`, `--monochrome_logs`, `--validate_params`, `--multiqc_logo`, `--multiqc_methods_description`, `--max_multiqc_email_size`, institutional config parameters; new profiles (`test_full`, podman, shifter, charliecloud, wave, arm64, emulate_amd64).
- The local `cambridge` profile and `--hpc_project` / `--hpc_partition` are removed: CSD3 runs use the nf-core/configs `cambridge` profile (`--project`, `--partition`).
- Versions file renamed `pipeline_info/nf_core_rnadegradome_software_mqc_versions.yml`; MultiQC adds the parameter summary and the methods description with tool citations.
- Docs: `docs/usage.md` (samplesheet and the pipeline-specific settings, moved from the README), `docs/output.md`, `CITATIONS.md`.
- Version `1.0.0dev` (was `0.1.0dev`).

### Development history before the template (v0.1.0dev)

### Added

- Repository skeleton: `main.nf`, `workflows/rnadegradome.nf`, `nextflow.config`, `conf/{base,modules,test,cambridge}.config`.
- Local modules `END_COUNTS`, `SRNA_SHUFFLE`, `CLEAVAGE_STATS` calling the degrseq subcommands
  of the same names (not yet connected to the workflow; their inputs come from Phase 4).
  Flags come from params of the same name: `nanopare_compat`, `min_aligned`,
  `multimapper_mode`, `write_coverage`, `n_shuffles`, `seed`, `fc_min`, `padj_max`, `rpm_min`,
  `collapse_nt`. degrseq is installed by pip from a pinned commit until it is on bioconda;
  no container yet.
- Local modules `SCALE_FACTOR`, `KDE_PEAKS`, `CAP_CLASS` (degrseq) and `GENE_REGIONS`
  (gffread table + bedtools merge: exons + `scale_factor_buffer` flanks per gene and strand).
  New params: `scale_factor_buffer`, `fraglen`, `body_strand`, `max_scale_factor`, `bandwidth`,
  `kernel_extent`, `min_length`, `min_rpm`, `min_uug`, `min_reads`. degrseq pin `0c0fc64`.

### Changed (23/12)

- `--tso_mask_motifs` is validated when the run starts (`assets/schema_tso_mask_motifs.json`, read by nf-schema): motifs A/C/G/T only in either case (seqkit runs without `--degenerate`, so an ambiguity code such as `N` or `R` silently masked nothing), each motif once, `mismatches` a whole number >= 0 and below the motif length. A bad sheet used to fail mid-run with a Groovy error or mask nothing.

### Changed (21/12)

- The six degrseq steps use the nf-core modules (`degrseq/endcounts`, `scalefactor`, `kdepeaks`, `capclass`, `srnashuffle`, `cleavagestats`, nf-core/modules#14531, #14545, #14558, #14563, #14576, #14586) instead of local copies; processes are renamed `DEGRSEQ_ENDCOUNTS`, `DEGRSEQ_SCALEFACTOR`, `DEGRSEQ_KDEPEAKS`, `DEGRSEQ_CAPCLASS`, `DEGRSEQ_SRNASHUFFLE`, `DEGRSEQ_CLEAVAGESTATS`. `gstar` updated to the version that reads gzipped FASTA (nf-core/modules#14578, #14588).
- `--srna_fasta` ending in `.gz` goes straight to `DEGRSEQ_SRNASHUFFLE` and `GSTAR`, which unzip it themselves; `GUNZIP_SRNA` (DL-128) is removed.
- `--seed` reaches srna-shuffle through `ext.args` (the nf-core module has no seed input).
- Shuffled sRNA FASTA (work file) and `cleavage/<sample>.<class>.shuffled_values.tsv.gz` are gzipped; `bin/plot_results.R` reads `.tsv` and `.tsv.gz`.
- `DEGRSEQ_ENDCOUNTS` keeps the output names `<sample>_<library>.*` (`ext.prefix = meta.id`; the module default adds the library again).

### Changed (Phase 4 decisions, 23/11)

- UMI parameters follow nf-core/rnaseq: `--with_umi`, `--umitools_extract_method`,
  `--umitools_bc_pattern`, `--skip_umi_dedup` (DL-096). `--umitools_grouping_method` (default `directional`, as rnaseq) (DL-097).
- `--star_preset nanopare` is the default; `divergent` for samples far from the reference.
  README section "Alignment settings" (DL-099).
- A 5P library without a BODY library of the same sample is an error (DL-100).
- Samplesheet columns `tso_seq` and `read_starts_after_tso` and their params removed: nothing read them (TSO masking uses `assets/tso_mask_motifs.csv`; read structure is set by the UMI params) (DL-105).
- `--trim_polya` (default off): cutadapt `--poly-a` on all libraries; a run parameter, not a samplesheet column (DL-102).

### Changed (02/12)

- `--srna_fasta` needs `--srna_table` (sRNA, class, family); the run stops at start without it (DL-106).
- GSTAr comes from bioconda (`gstar` 1.0); `--gstar` (path to `GSTAr.pl`) removed. The local `GSTAR` module is a copy of the module proposed to nf-core/modules; slice sites are extracted by nf-core `GAWK`, sorted so the output is stable across runs (DL-107).
- GSTAr now runs through the nf-core `gstar` module (nf-core/modules#14459, `b2f13b0`); the local copy is removed. `-q` moved from the module script to `ext.args` (`-q -t -a`). The module trims FASTA headers to the first word and unwraps sRNA sequences; on the nanoPARE test sRNAs (587 vs 379 transcripts) slice sites are byte-identical to the local module, raw GSTAr rows differ only in order.
- QC report (DL-118): FastQC on raw and trimmed reads (`fastqc/raw/`, `fastqc/trimmed/`), MultiQC (`multiqc/`) with FastQC, cutadapt, UMI-tools, STAR and a custom general-stats table of STAR "unmapped: too short" / "too many mismatches" (DL-082; warning colour above 30 % / 10 %, provisional, set in `assets/multiqc_config.yml`). Software versions from the `versions` topic go to `pipeline_info/rnadegradome_software_mqc_versions.yml` and the report. New params `skip_fastqc`, `skip_multiqc`, `multiqc_config`, `multiqc_title`.
- Library cap-fraction QC (DL-078, DL-084): per 5P library, uG as % of 5P in annotated TSS windows (±50 nt, one transcript per gene: longest CDS, then longest transcript), on all reads and on unique reads (extra `END_COUNTS_UNIQUE` run, `--multimapper_mode unique`), without windows within 10 kb of annotated rRNA, at internal exon positions (> 500 nt from any same-strand transcript start) and on the mitochondrial sequence; TSS (no rRNA) / internal ratio (MultiQC warning below 8, provisional); share of 5P on annotated rRNA. Table in MultiQC and `qc/cap_fraction_mqc.tsv`. Local modules `CAP_QC_REGIONS`, `CAP_FRACTION_QC` (bedtools + awk). New params `skip_cap_qc`, `mito_name` (default: GFF region with `genome=mitochondrion`, else chrM/MT/M/mito).
- Outputs (DL-119, DL-121, DL-122): final BAMs (5P deduplicated with `--with_umi`), coordinate-sorted with index, in `alignment/` (nf-core `SAMTOOLS_SORT`). Per-gene 5P counts per condition in `end_class/<condition>.{capped,noncapped}.counts.tsv`: reads in capped features (classes S P D U I) and in exons outside capped features, each gene on its own strand's TSO-masked track, one column per sample plus the counted length; local module `GENE_COUNTS` (bedtools + awk). The original's tables (`endClass.sh` l.396–412) left out class S, reported both strand tracks for every gene and added 1 nt at the end; `--nanopare_compat` reproduces them (test set: capped byte-identical, noncapped equal to 2e-15). New param `write_density` (default off) passes `--write_density` to kde-peaks; tracks go to `end_graph/features/`.
- TSO mask motifs are a required input (DL-120): `--tso_mask_motifs` has no default, because the motifs depend on the library's template-switching oligo, not the genome; the run stops at start without it. `--skip_tso_mask` (default off) is for libraries made without template switching. nanoPARE's list is kept as `assets/tso_mask_motifs_nanopare.csv` (renamed from `tso_mask_motifs.csv`) and set by the test profile. README section "TSO mask".
- Results plots (DL-124): local module `PLOT_RESULTS` (R 4.5.3, ggplot2 4.0.5, optparse; Wave container), script `bin/plot_results.R`, one task per condition, PDFs in `plots/`. Feature classes and cap fraction always; with `--srna_fasta` also significant sites per small RNA (replicate bars side by side), fold change vs adjusted p per sample and class, and nanoPARE's ECDF pages per sample, class and window (one multi-page PDF instead of the original's one file per sRNA). Feature-class counts and significant-site counts per library go to MultiQC (`plots/{feature_classes,significant_sites}_mqc.tsv`). New param `skip_plots`. `CLASSIFICATION` emits the classified beds; `CLEAVAGE` emits all four tables per sample.
- `SRNA_SHUFFLE` stub writes one FASTA record: with an empty file the shuffled GSTAr branch got no chunks, so the stub run silently never reached `CLEAVAGE_STATS` (stub run with sRNA inputs: 111 tasks, not 99).
- Optional low-complexity filter (DL-115): `--low_complexity_filter` (default off, as nanoPARE `--icomp 0`) runs nf-core `fastp` on 5P reads after cutadapt, with only `--low_complexity_filter --complexity_threshold <--complexity_threshold>` active (adapter, quality, length, poly-G off; checked: without the filter the output equals the input, single- and paired-end). Reports in `trimming/fastp/` and MultiQC. Not equivalent to I-complexity: on the test reads `--icomp 0.15` drops 0 reads, fastp 30 % drops 5–59 per library (`answers/scratch/14_12_2026_complexity_check/`). README section "Low-complexity filter". The planned `complexity-filter` subcommand is dropped.
- Stub runs of `END_COUNTS` and `SCALE_FACTOR` create the optional files that `--write_coverage` / `--write_genes` add, as real runs do.
- `KDE_PEAKS` and `CAP_CLASS` memory follows the longest chromosome in the `.fai`: degrseq 0.1.0 holds a whole chromosome per strand in memory, so the 6 GB of `process_single` failed for large genomes (human chr1: about 8 GB for `cap-class`, more for `kde-peaks`). Memory is 1 GB + 100 B (`KDE_PEAKS`) or 48 B (`CAP_CLASS`) per nt of the longest chromosome, at least 6 GB, doubled on retry; measured on a 100 Mb chromosome (`nanopare_nfcore_design/package_build/18_12_2026_cap-class_memory.md`). Arabidopsis stays at 6 GB; human chr1: 26 / 13 GB.
- Pipeline test (nf-test): `tests/default.nf.test`, a real run and a stub run on a 60 kb data set in `tests/data/`, compared with a saved snapshot. README section "Tests".
- Gzipped genome: a `--fasta` ending in `.gz` is unzipped once with nf-core `gunzip` in `PREPARE_GENOME`, because `samtools faidx`, STAR and `end-counts` need a plain file; `SEQKIT_LOCATE` reads the `.gz` directly. Before, the schema accepted `.gz` but the run failed at `samtools faidx`. Plain genomes skip the step. Gzipped annotations already worked (the gffread module and `CAP_QC_REGIONS` unzip them on the fly); their output names no longer contain `.gff` / `.gtf`.
- Gzipped small RNA FASTA (DL-128): a `--srna_fasta` ending in `.gz` is unzipped once with nf-core `gunzip` (`GUNZIP_SRNA`, not published), because `srna-shuffle` (degrseq 0.1.0) and the gstar module read plain FASTA only. Before, a gzipped file failed at `SRNA_SHUFFLE`. The schema now checks the file extension (`.fa`, `.fasta`, `.fna`, optionally `.gz`), as for `--fasta`. The pipeline test gives `srna.fa.gz`; results unchanged.
- `genome.tso_mask.bed` has a fixed row order; before, hits with the same start changed places between runs. Masked positions unchanged.
- `cap_fraction_mqc.tsv` and the plot tables list their rows in a fixed order (by file name); before, the order changed between runs.
- degrseq modules prepared for nf-core/modules: `END_COUNTS` takes the library type as an input (no custom `meta` field) and needs the FASTA only for 5P; `SRNA_SHUFFLE` takes the seed as an input (`--seed` in `ext.args` wins); every output has an explicit name (`coverage` / `coverage_unstranded`, `fasta` / `fasta_sets`, `density` as plus and minus). Results unchanged.
- ECDF plots: a small RNA without shuffled sites gets a page saying so (p = 1) instead of empty panels.
- Test profile covers the cleavage section: 5 small RNAs from nanoPARE's `anno.mir.tas.fa` (`assets/srna_test.fa`, `assets/srna_table_test.tsv`), `n_shuffles = 10`. First real run (docker, 15/12): 111/111 tasks in under 2 min. With `--n_shuffles 1000` miR173 → TAS1C and TAS2 are significant in all 3 replicates.
- degrseq from bioconda: the six degrseq modules (`END_COUNTS`, `SCALE_FACTOR`, `KDE_PEAKS`, `CAP_CLASS`, `SRNA_SHUFFLE`, `CLEAVAGE_STATS`) use `bioconda::degrseq=0.1.0` (merged 14/12, bioconda/bioconda-recipes#73126) instead of a pip install of commit `0c0fc64`, with a Seqera Wave container (`community.wave.seqera.io/library/degrseq:0.1.0--58ec54e1dc9aab9c`, Singularity URL alongside) and conda lock files; they had no container before. 0.1.0 has the same code as `0c0fc64` (the release commit changed only version, metadata and docs).

### Changed (03/12)

- UMI deduplication runs once per read: umi_tools dedups each read's first alignment (`HI:1`), then all alignments of the surviving reads are kept (nf-core `SAMTOOLS_VIEW`, local `KEEP_READS`). Before, each alignment was deduplicated on its own, which split multimapped reads across PCR copies (DL-108).
- Adapters are one run parameter, `--adapters` (`nextera`, the default, or comma-separated sequences); the samplesheet column `adapters` and the undefined value `truseq` (which made cutadapt fail) are removed. Trimming stays cutadapt without auto-detection or quality trimming; README section "Adapter trimming" explains the difference from nf-core/rnaseq (DL-109).
- BODY reads are not trimmed at the 5′ end; reads starting with adapter sequence (seen in GenXPro BODY libraries) are dropped at alignment on purpose (README, DL-110).

### Deliberate differences from nanoPARE

- Paired-end 5P libraries are aligned `--alignEndsType Local` (with ≥ 90 % of the read pair aligned), like single-end 5P. The original aligns every paired-end library end-to-end, so the cap G is never soft-clipped and a paired-end 5P library has no cap signal (known issue 41). `--nanopare_compat` keeps end-to-end; BODY is unchanged (DL-114).

- EndCut window: the up-flank never includes the nt next to the slice site. The original
  includes it for sites within W nt of the transcript start (known issue 32); `--nanopare_compat`
  reproduces that (DL-098).
- Feature classes: when `bedtools closest` finds no exon it prints gene `.` and distance −1.
  The original labels such features U (upstream of a gene) and lets `.` = `.` count as
  "same gene" in the intron tests (known issue 55). Default ignores these rows; nanoPARE test
  set: 3 of 602 features change (1 → N, 2 → IA). `--nanopare_compat` reproduces (DL-103).
