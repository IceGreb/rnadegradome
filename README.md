<h1>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/nf-core-rnadegradome_logo_dark.png">
    <img alt="nf-core/rnadegradome" src="docs/images/nf-core-rnadegradome_logo_light.png">
  </picture>
</h1>

[![Open in GitHub Codespaces](https://img.shields.io/badge/Open_In_GitHub_Codespaces-black?labelColor=grey&logo=github)](https://github.com/codespaces/new/nf-core/rnadegradome)
[![GitHub Actions CI Status](https://github.com/nf-core/rnadegradome/actions/workflows/nf-test.yml/badge.svg)](https://github.com/nf-core/rnadegradome/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/nf-core/rnadegradome/actions/workflows/linting.yml/badge.svg)](https://github.com/nf-core/rnadegradome/actions/workflows/linting.yml)[![AWS CI](https://img.shields.io/badge/CI%20tests-full%20size-FF9900?labelColor=000000&logo=Amazon%20AWS)](https://nf-co.re/rnadegradome/results)[![Cite with Zenodo](http://img.shields.io/badge/DOI-10.5281/zenodo.XXXXXXX-1073c8?labelColor=000000)](https://doi.org/10.5281/zenodo.XXXXXXX)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A526.04.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.2.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.2.2)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![Launch on Seqera Platform](https://img.shields.io/badge/Launch%20%F0%9F%9A%80-Seqera%20Platform-%234256e7)](https://cloud.seqera.io/launch?pipeline=https://github.com/nf-core/rnadegradome)

[![Get help on Slack](http://img.shields.io/badge/slack-nf--core%20%23rnadegradome-4A154B?labelColor=000000&logo=slack)](https://nfcore.slack.com/channels/rnadegradome)[![Follow on Bluesky](https://img.shields.io/badge/bluesky-%40nf__core-1185fe?labelColor=000000&logo=bluesky)](https://bsky.app/profile/nf-co.re)[![Follow on Mastodon](https://img.shields.io/badge/mastodon-nf__core-6364ff?labelColor=FFFFFF&logo=mastodon)](https://mstdn.science/@nf_core)[![Watch on YouTube](http://img.shields.io/badge/youtube-nf--core-FF0000?labelColor=000000&logo=youtube)](https://www.youtube.com/c/nf-core)

## Introduction

**nf-core/rnadegradome** maps RNA 5′ ends genome-wide and finds small RNA-directed cleavage sites from paired 5′-end (5P) and gene-body (BODY) sequencing libraries. It is a reimplementation of nanoPARE (Schon et al. 2018, _Genome Research_ 28:1931–1942): it calls 5′ end features, separates capped (transcription start) from noncapped (cleavage or decay) features, and tests miRNA and tasiRNA target sites against shuffled small RNAs.

![nf-core/rnadegradome metro map](docs/images/rnadegradome_metro_map.svg)

1. Reference preparation: STAR index, transcriptome, annotation classes, TSO strand-invasion mask ([`gffread`](https://github.com/gpertea/gffread), [`SeqKit`](https://bioinf.shenwei.me/seqkit/), [`BEDTools`](https://bedtools.readthedocs.io/))
2. Read QC and trimming ([`FastQC`](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/), [`cutadapt`](https://cutadapt.readthedocs.io/); optional [`fastp`](https://github.com/OpenGene/fastp) low-complexity filter, [`UMI-tools`](https://github.com/CGATOxford/UMI-tools), [`SortMeRNA`](https://github.com/sortmerna/sortmerna))
3. Alignment ([`STAR`](https://github.com/alexdobin/STAR), [`SAMtools`](https://www.htslib.org/))
4. 5′ end and untemplated-G (cap) counts per strand ([`degrseq end-counts`](https://github.com/IceGreb/degrseq))
5. Feature calling: TSO mask, BODY scale factor, subtractive kernel density peaks (`degrseq scale-factor`, `degrseq kde-peaks`)
6. Classification: replicable features, capped / noncapped, annotation classes (`degrseq cap-class`)
7. Cap masking and transcript-coordinate tracks of the dominant isoforms
8. Optional cleavage sites: target prediction with [`GSTAr`](https://github.com/MikeAxtell/GSTAr) against shuffled small RNAs, statistics per library (`degrseq srna-shuffle`, `degrseq cleavage-stats`)
9. Plots per condition and QC report ([`MultiQC`](http://multiqc.info/))

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/get_started/environment_setup/overview) on how to set-up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/get_started/run-your-first-pipeline) with `-profile test` before running the workflow on actual data.

First, prepare a samplesheet with one row per library. The 5P and BODY libraries of one biological sample share `sample`; replicates of one condition share `condition`:

`samplesheet.csv`:

```csv
sample,condition,library,fastq_1,fastq_2
flower_1,flower,5P,flower_1_5P.fastq.gz,
flower_1,flower,BODY,flower_1_BODY.fastq.gz,
flower_2,flower,5P,flower_2_5P.fastq.gz,
flower_2,flower,BODY,flower_2_BODY.fastq.gz,
```

Now, you can run the pipeline using:

```bash
nextflow run nf-core/rnadegradome \
   -profile <docker/singularity/.../institute> \
   --input samplesheet.csv \
   --fasta genome.fa \
   --gff annotation.gff3 \
   --tso_mask_motifs tso_motifs.csv \
   --outdir <OUTDIR>
```

Add `--srna_fasta` and `--srna_table` to find small RNA cleavage sites. The TSO motif sheet depends on the library kit; see the [usage documentation](https://nf-co.re/rnadegradome/usage).

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files).

For more details and further functionality, please refer to the [usage documentation](https://nf-co.re/rnadegradome/usage) and the [parameter documentation](https://nf-co.re/rnadegradome/parameters).

## Pipeline output

To see the results of an example test run with a full size dataset refer to the [results](https://nf-co.re/rnadegradome/results) tab on the nf-core website pipeline page.
For more details about the output files and reports, please refer to the
[output documentation](https://nf-co.re/rnadegradome/output).

## Credits

nf-core/rnadegradome was originally written by Nikolaos Vergoulidis.

nanoPARE, the method it reimplements, was developed by Michael A. Schon and Michael D. Nodine (Schon et al. 2018).

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](docs/CONTRIBUTING.md).

For further information or help, don't hesitate to get in touch on the [Slack `#rnadegradome` channel](https://nfcore.slack.com/channels/rnadegradome) (you can join with [this invite](https://nf-co.re/join/slack)).

## Citations

<!-- If you use nf-core/rnadegradome for your analysis, please cite it using the following doi: [10.5281/zenodo.XXXXXX](https://doi.org/10.5281/zenodo.XXXXXX) -->

If you use nf-core/rnadegradome, please also cite nanoPARE:

> Schon MA, Kellner MJ, Plotnikova A, Hofmann F, Nodine MD (2018). NanoPARE: parallel analysis of RNA 5′ ends from low-input RNA. _Genome Research_ 28:1931–1942. doi: [10.1101/gr.239202.118](https://doi.org/10.1101/gr.239202.118)

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

You can cite the `nf-core` publication as follows:

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
