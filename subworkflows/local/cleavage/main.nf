/*
    CLEAVAGE: sRNA shuffles, GSTAr target prediction, window counts, statistics (optional, --srna_fasta)
    Replaces EndCut.pipeline (sRNA_shuffler.py, nanoPARE_GSTAr_v02.sh, step 1, step 2; DL-027, DL-050)
*/

include { DEGRSEQ_SRNASHUFFLE         } from '../../../modules/nf-core/degrseq/srnashuffle/main'
include { GSTAR as GSTAR_REAL         } from '../../../modules/nf-core/gstar/main'
include { GSTAR as GSTAR_SHUFFLED     } from '../../../modules/nf-core/gstar/main'
include { GAWK as GAWK_GSTAR_REAL     } from '../../../modules/nf-core/gawk/main'
include { GAWK as GAWK_GSTAR_SHUFFLED } from '../../../modules/nf-core/gawk/main'
include { CLEAVAGE_WINDOW             } from '../../../modules/local/cleavage_window/main'
include { DEGRSEQ_CLEAVAGESTATS       } from '../../../modules/nf-core/degrseq/cleavagestats/main'

workflow CLEAVAGE {
    take:
    bedgraphs     // [ meta, transcript.capmasked.bedgraph ] per sample
    transcriptome // [ meta, fasta ]

    main:
    // class and family per sRNA (DL-106)
    if (!params.srna_table) {
        error("--srna_fasta needs --srna_table (TSV: sRNA, class, family)")
    }
    def to_bed = file("${projectDir}/assets/awk/gstar_to_bed.awk", checkIfExists: true)
    // plain or .gz: the nf-core srnashuffle and gstar modules unzip it themselves
    ch_srna = channel.value([ [id: 'srna'], file(params.srna_fasta, checkIfExists: true) ])

    DEGRSEQ_SRNASHUFFLE ( ch_srna ) // --seed via ext.args
    GSTAR_REAL ( ch_srna, transcriptome )
    // combined layout (DL-101): GSTAr on chunks, sites pooled without set numbers (DL-050)
    GSTAR_SHUFFLED (
        DEGRSEQ_SRNASHUFFLE.out.fasta
            .flatMap { _meta, fa -> fa.splitFasta(by: params.gstar_chunk_size, file: true) }
            .map { chunk -> [ [id: chunk.baseName], chunk ] },
        transcriptome
    )
    // slice sites, Allen <= 6 (DL-107)
    GAWK_GSTAR_REAL ( GSTAR_REAL.out.alignments.map { meta, txt -> [ meta, txt, 'pred_sites.bed' ] }, to_bed, false )
    GAWK_GSTAR_SHUFFLED ( GSTAR_SHUFFLED.out.alignments.map { meta, txt -> [ meta, txt, 'pred_sites.bed' ] }, to_bed, false )
    ch_shuffled = GAWK_GSTAR_SHUFFLED.out.output
        .map { _meta, bed -> bed }
        .collectFile(name: 'shuffled.pred_sites.bed', sort: { f -> f.name })
        .map { bed -> [ [id: 'srna_shuffled'], bed ] }

    ch_sites = GAWK_GSTAR_REAL.out.output.map { _meta, bed -> [ 'real', bed ] }
        .mix(ch_shuffled.map { _meta, bed -> [ 'shuffled', bed ] })
    CLEAVAGE_WINDOW (
        bedgraphs.combine(ch_sites).combine(channel.of(20, 50))
            .map { meta, bg, set, sites, w -> [ meta + [set: set, window: w], bg, sites ] }
    )
    ch_tables = CLEAVAGE_WINDOW.out.sites
        .map { meta, t -> [ meta - meta.subMap(['set', 'window']), [ "${meta.set}_${meta.window}", t ] ] }
        .groupTuple(size: 4)
        .map { meta, pairs -> def m = pairs.collectEntries(); [ meta, m['real_20'], m['real_50'], m['shuffled_20'], m['shuffled_50'] ] }

    DEGRSEQ_CLEAVAGESTATS (
        ch_tables,
        [
            [ id:'srna_annotation' ],
            file(params.srna_table, checkIfExists: true),
            params.srna_precursors   ? file(params.srna_precursors, checkIfExists: true)   : [],
            params.validated_targets ? file(params.validated_targets, checkIfExists: true) : [],
            params.gene_aliases      ? file(params.gene_aliases, checkIfExists: true)      : []
        ]
    )

    emit:
    significant = DEGRSEQ_CLEAVAGESTATS.out.significant
    tables      = DEGRSEQ_CLEAVAGESTATS.out.detected            // [ meta, [ detected, significant, window_tests, shuffled_values tables ] ] per sample
        .join(DEGRSEQ_CLEAVAGESTATS.out.significant)
        .join(DEGRSEQ_CLEAVAGESTATS.out.window_tests)
        .join(DEGRSEQ_CLEAVAGESTATS.out.shuffled_values)
        .map { meta, d_mir, d_tas, s_mir, s_tas, w_mir, w_tas, v_mir, v_tas -> [ meta, [ d_mir, d_tas, s_mir, s_tas, w_mir, w_tas, v_mir, v_tas ] ] }
    stats       = DEGRSEQ_CLEAVAGESTATS.out.stats.mix(DEGRSEQ_SRNASHUFFLE.out.stats)
}
