/*
    CLASSIFICATION: replicable regions, capped / noncapped split, annotation classes (per condition)
    Replaces endClass.sh l.164-352 (DL-081, DL-083)
*/

include { REPLICABLE_REGIONS } from '../../../modules/local/replicable_regions/main'
include { CAP_CLASS          } from '../../../modules/local/cap_class/main'
include { CLASSIFY_FEATURES  } from '../../../modules/local/classify_features/main'

workflow CLASSIFICATION {
    take:
    features          // [ meta, end_features.bed ] per sample
    masked            // [ meta, 5P plus, 5P minus, uG plus, uG minus ] per sample
    sizes             // [ meta, sizes ]
    single_exon_genes // [ meta, bed ]
    terminal_exons    // [ meta, bed ]
    exons_by_gene     // [ meta, bed ]

    main:
    REPLICABLE_REGIONS (
        features.map { meta, bed -> [ [ id: meta.condition, condition: meta.condition ], bed ] }.groupTuple().map { meta, beds -> [ meta, beds.sort { b -> b.name } ] }
    )

    // replicate order the same in all four lists
    ch_tracks = masked
        .map { meta, p, m, up, um -> [ [ id: meta.condition, condition: meta.condition ], [ meta.sample, p, m, up, um ] ] }
        .groupTuple()
        .map { meta, reps -> def r = reps.sort { x -> x[0] }; [ meta, r*.getAt(1), r*.getAt(2), r*.getAt(3), r*.getAt(4) ] }
    CAP_CLASS ( ch_tracks.join(REPLICABLE_REGIONS.out.bed), sizes )

    CLASSIFY_FEATURES (
        CAP_CLASS.out.peaks.join(CAP_CLASS.out.capped).join(CAP_CLASS.out.noncapped),
        single_exon_genes,
        terminal_exons,
        exons_by_gene,
        params.upstream
    )

    emit:
    sums        = CAP_CLASS.out.sums          // [ meta, 5P sum plus, 5P sum minus ] per condition
    capped      = CAP_CLASS.out.capped        // [ meta, capped.bed ]
    features    = CLASSIFY_FEATURES.out.features
    stats       = CAP_CLASS.out.stats
}
