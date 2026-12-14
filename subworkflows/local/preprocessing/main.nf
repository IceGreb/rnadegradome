/*
    PREPROCESSING: FastQC (raw, trimmed), UMI extraction (5P, --with_umi), adapter trimming,
    optional low-complexity filter (5P, --low_complexity_filter)
    Replaces endMap.sh l.261-370 (cutadapt two-pass + short-read drop, DL-006)
*/

include { UMITOOLS_EXTRACT } from '../../../modules/nf-core/umitools/extract/main'
include { CUTADAPT         } from '../../../modules/nf-core/cutadapt/main'
include { FASTP            } from '../../../modules/nf-core/fastp/main'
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

    // optional low-complexity filter, 5P only, after trimming (as endMap.sh l.326-333 --icomp; DL-115).
    // fastp complexity, not nanoPARE's I-complexity: thresholds do not carry over
    ch_trimmed = CUTADAPT.out.reads
    ch_fastp_json = channel.empty()
    if (params.low_complexity_filter) {
        ch_filter = CUTADAPT.out.reads.branch { meta, _fq ->
            five: meta.library == '5P'
            other: true
        }
        FASTP ( ch_filter.five.map { meta, fq -> [ meta, fq, [] ] }, false, false, false )
        ch_trimmed = FASTP.out.reads.mix(ch_filter.other)
        ch_fastp_json = FASTP.out.json
    }

    if (!params.skip_fastqc) {
        FASTQC_TRIMMED ( ch_trimmed )
        ch_fastqc = ch_fastqc.mix(FASTQC_TRIMMED.out.zip)
    }

    emit:
    reads        = ch_trimmed             // [ meta, fastq(s) ]
    cutadapt_log = CUTADAPT.out.log
    fastp_json   = ch_fastp_json          // [ meta, json ] (--low_complexity_filter)
    umi_log      = UMITOOLS_EXTRACT.out.log
    fastqc_zip   = ch_fastqc               // [ meta, zip ]
}
