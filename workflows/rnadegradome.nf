/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RNADEGRADOME main workflow
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Sections follow docs/images/rnadegradome_metro_map.svg:
      0 PREPARE_GENOME    reference files (index, chrom sizes, mask BED, classes)
      1 PREPROCESSING     QC, adapter trimming, TSO prefix tag, complexity filter
      2 ALIGNMENT         STAR, sort/index, optional k-mer bias correction
      3 END_COUNTING      5′-end and untemplated-G counts per strand
      4 FEATURE_CALLING   strand-invasion mask, scaling factor, subtractive KDE, peaks
      5 CLASSIFICATION    replicate merge, capped / noncapped
      6 CAP_MASKING       cap masking, genome → transcript coordinates
      7 CLEAVAGE          optional: sRNA target prediction and cleavage statistics
----------------------------------------------------------------------------------------
*/

include { samplesheetToList } from 'plugin/nf-schema'
include { PREPARE_GENOME    } from '../subworkflows/local/prepare_genome/main'

// Cross-row checks the schema can't express; returns [meta, [fastq(s)]] per library
def parseSamplesheet(rows) {
    def libraries = rows.collect { meta, fq1, fq2 ->
        def chem = [
            adapters             : meta.adapters ?: params.adapters,
            tso_seq              : meta.tso_seq ?: params.tso_seq,
            read_starts_after_tso: meta.read_starts_after_tso instanceof Boolean ? meta.read_starts_after_tso : params.read_starts_after_tso,
        ]
        def single_end = !fq2
        [ meta + chem + [id: "${meta.sample}_${meta.library}", single_end: single_end], single_end ? [fq1] : [fq1, fq2] ]
    }
    def five_prime = libraries.findAll { lib -> lib[0].library == '5P' }.collect { lib -> lib[0].sample } as Set
    def body_only  = libraries.findAll { lib -> lib[0].library == 'BODY' && !(lib[0].sample in five_prime) }.collect { lib -> lib[0].sample }
    if (body_only) {
        error("BODY libraries without a 5P library of the same sample: ${body_only.join(', ')}")
    }
    def reps = libraries.findAll { lib -> lib[0].library == '5P' }.groupBy { lib -> lib[0].condition }
    reps.each { condition, libs ->
        if (libs.size() < 2) {
            log.warn("Condition '${condition}' has ${libs.size()} 5P library; replicable features need at least 2")
        }
    }
    return libraries
}

workflow RNADEGRADOME {
    main:
    if (!params.gtf && !params.gff) {
        error("One of --gtf or --gff is required")
    }

    ch_samplesheet = channel.fromList(
        parseSamplesheet(samplesheetToList(params.input, "${projectDir}/assets/schema_input.json"))
    )
    ch_samplesheet.view { meta, _reads -> "library: ${meta.id} (${meta.condition}, ${meta.single_end ? 'SE' : 'PE'})" }

    // 0. Reference preparation
    PREPARE_GENOME (
        file(params.fasta, checkIfExists: true),
        file(params.gtf ?: params.gff, checkIfExists: true),
        params.star_index ? file(params.star_index, checkIfExists: true) : null,
        file(params.tso_mask_motifs, checkIfExists: true)
    )
}
