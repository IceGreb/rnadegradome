/*
    ALIGNMENT: STAR (5P local, BODY end-to-end), UMI deduplication of 5P reads
    Replaces endMap.sh l.150-171 + l.373-377; dedup is new (DL-070), once per read (DL-108)
*/

include { GAWK as GAWK_INTRON_LIMIT              } from '../../../modules/nf-core/gawk/main'
include { STAR_ALIGN                             } from '../../../modules/nf-core/star/align/main'
include { SAMTOOLS_SORT                          } from '../../../modules/nf-core/samtools/sort/main'
include { SAMTOOLS_VIEW as SAMTOOLS_VIEW_HI1     } from '../../../modules/nf-core/samtools/view/main'
include { UMITOOLS_DEDUP                         } from '../../../modules/nf-core/umitools/dedup/main'
include { KEEP_READS                             } from '../../../modules/local/keep_reads/main'
include { SAMTOOLS_SORT as SAMTOOLS_SORT_NAME    } from '../../../modules/nf-core/samtools/sort/main'
include { SAMTOOLS_SORT as SAMTOOLS_SORT_PUBLISH } from '../../../modules/nf-core/samtools/sort/main'

workflow ALIGNMENT {
    take:
    reads      // [ meta, fastq(s) ]
    star_index // [ meta, dir ]
    gtf        // [ meta, gtf ]
    table      // [ meta, gffread transcript table ]

    main:
    // STAR --alignIntronMax from the annotation: 99.9th percentile of introns, at least 10,000 (DL-082)
    GAWK_INTRON_LIMIT (
        table.map { meta, t -> [ meta, t, 'txt' ] },
        file("${projectDir}/assets/awk/intron_limit.awk", checkIfExists: true),
        false
    )
    ch_intron_max = GAWK_INTRON_LIMIT.out.output.map { _meta, f -> (f.text.trim() ?: '10000') as Integer } // empty in stub runs

    STAR_ALIGN (
        reads.combine(ch_intron_max).map { meta, fq, imax -> [ meta + [intron_max: imax], fq ] },
        star_index,
        gtf,
        false
    )
    ch_bam = STAR_ALIGN.out.bam.map { meta, bam -> [ meta - meta.subMap('intron_max'), bam ] }

    // UMI dedup needs coordinate order; end-counts needs a read's alignments adjacent (name order)
    ch_dedup = ch_bam.branch { meta, _bam ->
        dedup: params.with_umi && !params.skip_umi_dedup && meta.library == '5P'
        other: true
    }
    SAMTOOLS_SORT ( ch_dedup.dedup, [[], [], []], 'bai' )
    // dedup one line per read (HI:1), then keep every line of the surviving reads, so multimappers stay whole
    SAMTOOLS_VIEW_HI1 ( SAMTOOLS_SORT.out.bam.join(SAMTOOLS_SORT.out.index), [[], [], []], [[], []], [[], []], 'bai' )
    UMITOOLS_DEDUP ( SAMTOOLS_VIEW_HI1.out.bam.join(SAMTOOLS_VIEW_HI1.out.bai), true )
    KEEP_READS ( SAMTOOLS_SORT.out.bam.join(UMITOOLS_DEDUP.out.bam) )
    SAMTOOLS_SORT_NAME ( KEEP_READS.out.bam, [[], [], []], '' )
    ch_final = SAMTOOLS_SORT_NAME.out.bam.mix(ch_dedup.other)

    // published copy: coordinate order + index, the same alignments DEGRSEQ_ENDCOUNTS reads (DL-119)
    SAMTOOLS_SORT_PUBLISH ( ch_final, [[], [], []], 'bai' )

    emit:
    bam          = ch_final // [ meta, bam ] alignments of a read adjacent
    bam_sorted   = SAMTOOLS_SORT_PUBLISH.out.bam.join(SAMTOOLS_SORT_PUBLISH.out.index) // [ meta, bam, bai ]
    star_log     = STAR_ALIGN.out.log_final
    dedup_log    = UMITOOLS_DEDUP.out.log
    intron_max   = ch_intron_max
}
