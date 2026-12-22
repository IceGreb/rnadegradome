/*
    CLASSIFICATION: replicable regions, capped / noncapped split, annotation classes (per condition)
    Replaces endClass.sh l.164-352 (DL-081, DL-083)
*/

include { REPLICABLE_REGIONS } from '../../../modules/local/replicable_regions/main'
include { DEGRSEQ_CAPCLASS   } from '../../../modules/nf-core/degrseq/capclass/main'
include { CLASSIFY_FEATURES  } from '../../../modules/local/classify_features/main'
include { GENE_COUNTS        } from '../../../modules/local/gene_counts/main'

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
    DEGRSEQ_CAPCLASS ( ch_tracks.join(REPLICABLE_REGIONS.out.bed), sizes )

    CLASSIFY_FEATURES (
        DEGRSEQ_CAPCLASS.out.peaks.join(DEGRSEQ_CAPCLASS.out.capped).join(DEGRSEQ_CAPCLASS.out.noncapped),
        single_exon_genes,
        terminal_exons,
        exons_by_gene
    )

    // per-gene counts (DL-121): TSO-masked 5P tracks of the condition, sample order kept with the names
    ch_count_tracks = masked
        .map { meta, p, m, _up, _um -> [ [ id: meta.condition, condition: meta.condition ], [ meta.sample, p, m ] ] }
        .groupTuple()
        .map { meta, reps -> def r = reps.sort { x -> x[0] }; [ meta, r*.getAt(0), r*.getAt(1), r*.getAt(2) ] }
    GENE_COUNTS ( CLASSIFY_FEATURES.out.capped.join(ch_count_tracks), exons_by_gene )

    emit:
    sums        = DEGRSEQ_CAPCLASS.out.sums          // [ meta, 5P sum plus, 5P sum minus ] per condition
    capped      = DEGRSEQ_CAPCLASS.out.capped        // [ meta, capped.bed ]
    features    = CLASSIFY_FEATURES.out.features
    classified  = CLASSIFY_FEATURES.out.capped.join(CLASSIFY_FEATURES.out.noncapped) // [ meta, capped.classified.bed, noncapped.classified.bed ]
    stats       = DEGRSEQ_CAPCLASS.out.stats
    counts      = GENE_COUNTS.out.capped.join(GENE_COUNTS.out.noncapped) // [ meta, capped.counts.tsv, noncapped.counts.tsv ]
}
