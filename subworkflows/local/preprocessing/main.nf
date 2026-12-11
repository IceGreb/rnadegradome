/*
    PREPROCESSING: FastQC (raw, trimmed), UMI extraction (5P, --with_umi) and adapter trimming
    Replaces endMap.sh l.261-370 (cutadapt two-pass + short-read drop, DL-006)
*/

include { UMITOOLS_EXTRACT } from '../../../modules/nf-core/umitools/extract/main'
include { CUTADAPT         } from '../../../modules/nf-core/cutadapt/main'
include { FASTQC as FASTQC_RAW     } from '../../../modules/nf-core/fastqc/main'
include { FASTQC as FASTQC_TRIMMED } from '../../../modules/nf-core/fastqc/main'

workflow PREPROCESSING {
    take:
    reads // [ meta, [ fastq(s) ] ]

    main:
    if (params.remove_ribo_rna) {
        error("--remove_ribo_rna is not available yet (DL-084: SortMeRNA as in nf-core/rnaseq, to be added)")
    }

    // DL-118
    ch_fastqc = channel.empty()
    if (!params.skip_fastqc) {
        FASTQC_RAW ( reads )
        ch_fastqc = ch_fastqc.mix(FASTQC_RAW.out.zip)
    }

    // UMI + GGG prefix of 5P reads moved to the read name (DL-024, DL-029); rnaseq parameter names (DL-096)
    ch_branch = reads.branch { meta, _fq ->
        umi: params.with_umi && meta.library == '5P'
        other: true
    }
    UMITOOLS_EXTRACT ( ch_branch.umi )
    ch_extracted = UMITOOLS_EXTRACT.out.reads.mix(ch_branch.other)

    CUTADAPT ( ch_extracted )

    if (!params.skip_fastqc) {
        FASTQC_TRIMMED ( CUTADAPT.out.reads )
        ch_fastqc = ch_fastqc.mix(FASTQC_TRIMMED.out.zip)
    }

    emit:
    reads        = CUTADAPT.out.reads     // [ meta, fastq(s) ]
    cutadapt_log = CUTADAPT.out.log
    umi_log      = UMITOOLS_EXTRACT.out.log
    fastqc_zip   = ch_fastqc               // [ meta, zip ]
}
