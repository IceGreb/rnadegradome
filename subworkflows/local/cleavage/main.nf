/*
    CLEAVAGE: sRNA shuffles, GSTAr target prediction, window counts, statistics (optional, --srna_fasta)
    Replaces EndCut.pipeline (sRNA_shuffler.py, nanoPARE_GSTAr_v02.sh, step 1, step 2; DL-027, DL-050)
    --gstar_targets windows (default): GSTAr searches only windows around reads, and shuffles only sRNAs with a real site carrying reads;
    transcriptome (and --nanopare_compat): the original order, every set against the whole transcriptome.
*/

include { CLEAVAGE_TARGETS                            } from '../../../modules/local/cleavage_targets/main'
include { DEGRSEQ_SRNASHUFFLE                         } from '../../../modules/nf-core/degrseq/srnashuffle/main'
include { GSTAR as GSTAR_REAL                         } from '../../../modules/nf-core/gstar/main'
include { GSTAR as GSTAR_SHUFFLED                     } from '../../../modules/nf-core/gstar/main'
include { GAWK as GAWK_GSTAR_REAL                     } from '../../../modules/nf-core/gawk/main'
include { GAWK as GAWK_GSTAR_SHUFFLED                 } from '../../../modules/nf-core/gawk/main'
include { GAWK as GAWK_TESTABLE                       } from '../../../modules/nf-core/gawk/main'
include { SEQKIT_GREP as SEQKIT_GREP_TESTABLE         } from '../../../modules/nf-core/seqkit/grep/main'
include { CLEAVAGE_WINDOW as CLEAVAGE_WINDOW_REAL     } from '../../../modules/local/cleavage_window/main'
include { CLEAVAGE_WINDOW as CLEAVAGE_WINDOW_SHUFFLED } from '../../../modules/local/cleavage_window/main'
include { DEGRSEQ_CLEAVAGESTATS                       } from '../../../modules/nf-core/degrseq/cleavagestats/main'

workflow CLEAVAGE {
    take:
    bedgraphs     // [ meta, transcript.capmasked.bedgraph ] per sample
    transcriptome // [ meta, fasta ]

    main:
    // class and family per sRNA (DL-106)
    if (!params.srna_table) {
        error("--srna_fasta needs --srna_table (TSV: sRNA, class, family)")
    }
    def windows  = params.gstar_targets == 'windows' && !params.nanopare_compat
    def to_bed   = file("${projectDir}/assets/awk/gstar_to_bed.awk", checkIfExists: true)
    def testable = file("${projectDir}/assets/awk/testable_shuffle_ids.awk", checkIfExists: true)
    // plain or .gz: the nf-core srnashuffle and gstar modules unzip it themselves
    ch_srna = channel.value([ [id: 'srna'], file(params.srna_fasta, checkIfExists: true) ])

    // GSTAr targets: windows of +-cleavage_window_margin nt around reads in any sample, or the whole transcriptome
    if (windows) {
        CLEAVAGE_TARGETS (
            bedgraphs.map { _meta, bg -> bg }.collect(sort: { a, b -> a.name <=> b.name }).map { bgs -> [ [id: 'cleavage_targets'], bgs ] },
            transcriptome
        )
        ch_targets = CLEAVAGE_TARGETS.out.fasta
    } else {
        ch_targets = transcriptome
    }

    // real set in chunks of gstar_chunk_size (one chunk keeps the input file and the id 'srna')
    ch_real_chunks = ch_srna.flatMap { meta, fa ->
        def chunks = fa.splitFasta(by: params.gstar_chunk_size as Integer, file: true)
        chunks.size() <= 1 ? [ [ meta, fa ] ] : chunks.withIndex().collect { chunk, i -> [ [id: "${meta.id}.${i + 1}"], chunk ] }
    }
    GSTAR_REAL ( ch_real_chunks, ch_targets )
    // slice sites, Allen <= 6 (DL-107); windows mapped back to transcript coordinates (ext.args)
    GAWK_GSTAR_REAL ( GSTAR_REAL.out.alignments.map { meta, txt -> [ meta, txt, 'pred_sites.bed' ] }, to_bed, false )
    ch_real = GAWK_GSTAR_REAL.out.output
        .map { _meta, bed -> bed }
        .collectFile(name: 'srna.pred_sites.bed', sort: { f -> f.name })
        .map { bed -> [ 'real', bed ] }

    CLEAVAGE_WINDOW_REAL (
        bedgraphs.combine(ch_real).combine(channel.of(20, 50))
            .map { meta, bg, set, sites, w -> [ meta + [set: set, window: w], bg, sites ] }
    )

    // shuffles of all sRNAs (one seeded stream, so a subset gets the same shuffles as a full run)
    DEGRSEQ_SRNASHUFFLE ( ch_srna ) // --seed via ext.args
    if (windows) {
        // testable sRNAs: >= 1 real site with reads in any sample and window; only their shuffles go to GSTAr
        GAWK_TESTABLE (
            CLEAVAGE_WINDOW_REAL.out.sites.map { _meta, t -> t }.collect(sort: { a, b -> a.name <=> b.name })
                .map { ts -> [ [id: 'testable_shuffles'], ts, 'txt' ] },
            testable,
            false
        )
        SEQKIT_GREP_TESTABLE ( DEGRSEQ_SRNASHUFFLE.out.fasta, GAWK_TESTABLE.out.output.map { _meta, ids -> ids }, '' )
        ch_shuffled_fa = SEQKIT_GREP_TESTABLE.out.filter
    } else {
        ch_shuffled_fa = DEGRSEQ_SRNASHUFFLE.out.fasta
    }
    // combined layout (DL-101): GSTAr on chunks, sites pooled without set numbers (DL-050)
    GSTAR_SHUFFLED (
        ch_shuffled_fa
            .flatMap { _meta, fa -> fa.splitFasta(by: params.gstar_chunk_size as Integer, file: true) }
            .map { chunk -> [ [id: chunk.baseName], chunk ] },
        ch_targets
    )
    GAWK_GSTAR_SHUFFLED ( GSTAR_SHUFFLED.out.alignments.map { meta, txt -> [ meta, txt, 'pred_sites.bed' ] }, to_bed, false )
    // no testable sRNA: no chunk, so an empty shuffled set keeps the statistics running
    ch_shuffled = GAWK_GSTAR_SHUFFLED.out.output
        .map { _meta, bed -> bed }
        .ifEmpty('')
        .collectFile(name: 'shuffled.pred_sites.bed', sort: { f -> f instanceof Path ? f.name : '' })
        .map { bed -> [ 'shuffled', bed ] }

    CLEAVAGE_WINDOW_SHUFFLED (
        bedgraphs.combine(ch_shuffled).combine(channel.of(20, 50))
            .map { meta, bg, set, sites, w -> [ meta + [set: set, window: w], bg, sites ] }
    )
    ch_tables = CLEAVAGE_WINDOW_REAL.out.sites.mix(CLEAVAGE_WINDOW_SHUFFLED.out.sites)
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
