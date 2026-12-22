/*
    CAP_MASKING: dominant isoforms (per condition), cap mask + transcript bedgraphs (per sample)
    Replaces endMask.sh l.156-196 (DL-088-DL-093)
*/

include { DOMINANT_ISOFORMS } from '../../../modules/local/dominant_isoforms/main'
include { CAP_MASK          } from '../../../modules/local/cap_mask/main'

workflow CAP_MASKING {
    take:
    sums   // [ meta, 5P sum plus, 5P sum minus ] per condition
    capped // [ meta, capped.bed ] per condition
    tracks // [ meta, 5P plus, 5P minus ] per sample: TSO-masked (default) or raw DEGRSEQ_ENDCOUNTS ends (compat, DL-093)
    table  // [ meta, gffread transcript table ]

    main:
    DOMINANT_ISOFORMS ( sums, table )

    ch_group = capped.join(DOMINANT_ISOFORMS.out.list).map { meta, c, d -> [ meta.condition, c, d ] }
    CAP_MASK (
        tracks.map { meta, p, m -> [ meta.condition, meta, p, m ] }
            .combine(ch_group, by: 0)
            .map { _c, meta, p, m, c, d -> [ meta, p, m, c, d ] },
        table
    )

    emit:
    bedgraph = CAP_MASK.out.bedgraph       // [ meta, transcript.capmasked.bedgraph ]
    dominant = DOMINANT_ISOFORMS.out.list
}
