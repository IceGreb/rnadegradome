/*
    CLEAVAGE: sRNA shuffles, GSTAr target prediction, window counts, statistics (optional, --srna_fasta)
    Replaces EndCut.pipeline (sRNA_shuffler.py, nanoPARE_GSTAr_v02.sh, step 1, step 2; DL-027, DL-050)
*/

include { GUNZIP as GUNZIP_SRNA        } from '../../../modules/nf-core/gunzip/main'
include { SRNA_SHUFFLE                } from '../../../modules/local/srna_shuffle/main'
include { GSTAR as GSTAR_REAL         } from '../../../modules/nf-core/gstar/main'
include { GSTAR as GSTAR_SHUFFLED     } from '../../../modules/nf-core/gstar/main'
include { GAWK as GAWK_GSTAR_REAL     } from '../../../modules/nf-core/gawk/main'
include { GAWK as GAWK_GSTAR_SHUFFLED } from '../../../modules/nf-core/gawk/main'
include { CLEAVAGE_WINDOW             } from '../../../modules/local/cleavage_window/main'
include { CLEAVAGE_STATS              } from '../../../modules/local/cleavage_stats/main'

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
    // unzip a .gz sRNA FASTA once (DL-128): srna-shuffle (degrseq 0.1.0) and the installed gstar module need a plain file
    def srna_fasta = file(params.srna_fasta, checkIfExists: true)
    if (srna_fasta.name.endsWith('.gz')) {
        GUNZIP_SRNA ( channel.value([ [id: 'srna'], srna_fasta ]) )
        ch_srna = GUNZIP_SRNA.out.gunzip.first()
    } else {
        ch_srna = channel.value([ [id: 'srna'], srna_fasta ])
    }

    SRNA_SHUFFLE ( ch_srna, params.seed )
    GSTAR_REAL ( ch_srna, transcriptome )
    // combined layout (DL-101): GSTAr on chunks, sites pooled without set numbers (DL-050)
    GSTAR_SHUFFLED (
        SRNA_SHUFFLE.out.fasta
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

    CLEAVAGE_STATS (
        ch_tables,
        [ [ id:'srna_table' ], file(params.srna_table, checkIfExists: true) ],
        params.srna_precursors   ? [ [ id:'precursors' ], file(params.srna_precursors, checkIfExists: true) ]          : [ [:], [] ],
        params.validated_targets ? [ [ id:'validated_targets' ], file(params.validated_targets, checkIfExists: true) ] : [ [:], [] ],
        params.gene_aliases      ? [ [ id:'gene_aliases' ], file(params.gene_aliases, checkIfExists: true) ]           : [ [:], [] ]
    )

    emit:
    significant = CLEAVAGE_STATS.out.significant
    tables      = CLEAVAGE_STATS.out.detected            // [ meta, [ detected, significant, window_tests, shuffled_values tables ] ] per sample
        .join(CLEAVAGE_STATS.out.significant)
        .join(CLEAVAGE_STATS.out.window_tests)
        .join(CLEAVAGE_STATS.out.shuffled_values)
        .map { meta, d, s, w, v -> [ meta, [ d, s, w, v ].flatten() ] }
    stats       = CLEAVAGE_STATS.out.stats.mix(SRNA_SHUFFLE.out.stats)
}
