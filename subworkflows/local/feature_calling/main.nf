/*
    FEATURE_CALLING: TSO strand-invasion mask, scale factor, subtractive KDE + peaks (per sample)
    Replaces endGraph.sh l.154-333 (bedgraph_mask.py -U -> awk + bedtools subtract, DL-005)
*/

include { GAWK as GAWK_TSO_PLUS  } from '../../../modules/nf-core/gawk/main'
include { GAWK as GAWK_TSO_MINUS } from '../../../modules/nf-core/gawk/main'
include { BEDTOOLS_SUBTRACT      } from '../../../modules/nf-core/bedtools/subtract/main'
include { GENE_REGIONS           } from '../../../modules/local/gene_regions/main'
include { DEGRSEQ_SCALEFACTOR    } from '../../../modules/nf-core/degrseq/scalefactor/main'
include { DEGRSEQ_KDEPEAKS       } from '../../../modules/nf-core/degrseq/kdepeaks/main'

workflow FEATURE_CALLING {
    take:
    ends     // [ meta, plus, minus ] DEGRSEQ_ENDCOUNTS ends, 5P and BODY libraries
    cap      // [ meta, plus, minus ] DEGRSEQ_ENDCOUNTS cap tracks, 5P libraries
    tso_mask // [ meta, bed ] motif hits (PREPARE_GENOME)
    table    // [ meta, gffread transcript table ]
    sizes    // [ meta, sizes ]
    skip_tso_mask // boolean: libraries made without template switching (DL-120)

    main:
    ch_program = file("${projectDir}/assets/awk/tso_mask_positions.awk", checkIfExists: true)
    GAWK_TSO_PLUS  ( tso_mask.map { meta, bed -> [ meta + [strand: 'plus'], bed, 'bed' ] }, ch_program, false )
    GAWK_TSO_MINUS ( tso_mask.map { meta, bed -> [ meta + [strand: 'minus'], bed, 'bed' ] }, ch_program, false )
    ch_positions = GAWK_TSO_PLUS.out.output.mix(GAWK_TSO_MINUS.out.output).map { meta, bed -> [ meta.strand, bed ] }

    // 5P ends and cap tracks masked at the same positions (cap counted at the 5' end, DL-008; known issue 23)
    ch_five = ends.filter { meta, _p, _m -> meta.library == '5P' }
    ch_tracks = ch_five.map { meta, p, m -> [ meta, '5P', p, m ] }
        .mix(cap.map { meta, p, m -> [ meta, 'uG', p, m ] })
        .flatMap { meta, track, p, m -> [ [ 'plus', meta + [track: track, strand: 'plus'], p ], [ 'minus', meta + [track: track, strand: 'minus'], m ] ] }
        .combine(ch_positions, by: 0)
        .map { _strand, meta, bg, pos -> [ meta, bg, pos ] }
    BEDTOOLS_SUBTRACT ( ch_tracks )
    ch_subtracted = BEDTOOLS_SUBTRACT.out.bed
        .map { meta, bg -> [ meta - meta.subMap(['track', 'strand']), [ "${meta.track}_${meta.strand}", bg ] ] }
        .groupTuple(size: 4)
        .map { meta, pairs -> def m = pairs.collectEntries(); [ meta, m['5P_plus'], m['5P_minus'], m['uG_plus'], m['uG_minus'] ] }
    // without a mask the 5P and cap tracks pass through unchanged
    ch_masked = skip_tso_mask ? ch_five.join(cap) : ch_subtracted

    GENE_REGIONS ( table )

    // 5P (masked) and BODY of the same sample (pairing checked in parseSamplesheet, DL-100)
    ch_body = ends.filter { meta, _p, _m -> meta.library == 'BODY' }.map { meta, p, m -> [ meta.sample, p, m ] }
    ch_pairs = ch_masked.map { meta, p, m, _up, _um -> [ meta.sample, meta, p, m ] }
        .join(ch_body)
        .map { _s, meta, p, m, bp, bm -> [ meta, p, m, bp, bm ] }
    DEGRSEQ_SCALEFACTOR ( ch_pairs, GENE_REGIONS.out.bed ) // value channel (all GENE_REGIONS inputs are values)
    DEGRSEQ_KDEPEAKS ( ch_pairs.join(DEGRSEQ_SCALEFACTOR.out.factor), sizes )

    emit:
    masked   = ch_masked              // [ meta, 5P plus, 5P minus, uG plus, uG minus ] TSO-masked
    features = DEGRSEQ_KDEPEAKS.out.features // [ meta, end_features.bed ]
    factor   = DEGRSEQ_SCALEFACTOR.out.factor
    stats    = DEGRSEQ_SCALEFACTOR.out.stats.mix(DEGRSEQ_KDEPEAKS.out.stats)
}
