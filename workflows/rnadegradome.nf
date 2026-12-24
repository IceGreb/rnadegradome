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
      8 PLOT_RESULTS      results plots per condition (skip with --skip_plots)
----------------------------------------------------------------------------------------
*/

include { samplesheetToList } from 'plugin/nf-schema'
include { PREPARE_GENOME    } from '../subworkflows/local/prepare_genome/main'
include { PREPROCESSING     } from '../subworkflows/local/preprocessing/main'
include { ALIGNMENT         } from '../subworkflows/local/alignment/main'
include { DEGRSEQ_ENDCOUNTS } from '../modules/nf-core/degrseq/endcounts/main'
include { FEATURE_CALLING   } from '../subworkflows/local/feature_calling/main'
include { CLASSIFICATION    } from '../subworkflows/local/classification/main'
include { CAP_MASKING       } from '../subworkflows/local/cap_masking/main'
include { CLEAVAGE          } from '../subworkflows/local/cleavage/main'
include { GAWK as GAWK_STAR_UNMAPPED } from '../modules/nf-core/gawk/main'
include { DEGRSEQ_ENDCOUNTS as DEGRSEQ_ENDCOUNTS_UNIQUE } from '../modules/nf-core/degrseq/endcounts/main'
include { CAP_QC_REGIONS    } from '../modules/local/cap_qc_regions/main'
include { CAP_FRACTION_QC   } from '../modules/local/cap_fraction_qc/main'
include { PLOT_RESULTS      } from '../modules/local/plot_results/main'
include { MULTIQC           } from '../modules/nf-core/multiqc/main'

// versions topic -> MultiQC software versions YAML (process: {tool: version})
def versionsToYaml(rows) {
    def by_process = [:].withDefault { [:] }
    rows.each { process, tool, version -> by_process[process.tokenize(':')[-1]][tool] = version }
    by_process['Workflow'] = [Nextflow: workflow.nextflow.version, rnadegradome: workflow.manifest.version ?: 'dev']
    return by_process.sort().collect { process, tools ->
        "${process}:\n" + tools.sort().collect { tool, version -> "    ${tool}: ${version}" }.join('\n')
    }.join('\n') + '\n'
}

// TSO motif sheet, validated by assets/schema_tso_mask_motifs.json; returns [motif, mismatches] rows
def parseTsoMotifs(path) {
    def rows = samplesheetToList(path, "${projectDir}/assets/schema_tso_mask_motifs.json")
    def loose = rows.findAll { motif, mismatches -> mismatches >= motif.length() }
    if (loose) {
        error("--tso_mask_motifs: mismatches must be below the motif length, or every position matches: " +
            loose.collect { motif, mismatches -> "${motif},${mismatches}" }.join('; '))
    }
    def repeated = rows.countBy { motif, _mm -> motif.toUpperCase() }.findAll { _motif, n -> n > 1 }.keySet()
    if (repeated) {
        error("--tso_mask_motifs: motif listed more than once (case is ignored): ${repeated.sort().join(', ')}")
    }
    return rows
}

// Cross-row checks the schema can't express; returns [meta, [fastq(s)]] per library
def parseSamplesheet(rows) {
    def libraries = rows.collect { meta, fq1, fq2 ->
        def single_end = !fq2
        [ meta + [id: "${meta.sample}_${meta.library}", single_end: single_end], single_end ? [fq1] : [fq1, fq2] ]
    }
    def five_prime = libraries.findAll { lib -> lib[0].library == '5P' }.collect { lib -> lib[0].sample } as Set
    def body_only  = libraries.findAll { lib -> lib[0].library == 'BODY' && !(lib[0].sample in five_prime) }.collect { lib -> lib[0].sample }
    if (body_only) {
        error("BODY libraries without a 5P library of the same sample: ${body_only.join(', ')}")
    }
    // scale-factor and kde-peaks need BODY (DL-100)
    def body = libraries.findAll { lib -> lib[0].library == 'BODY' }.collect { lib -> lib[0].sample } as Set
    def five_only = (five_prime - body).sort()
    if (five_only) {
        error("5P libraries without a BODY library of the same sample: ${five_only.join(', ')}")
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
    // TSO motifs depend on the library's oligo, not the genome: no default (DL-120)
    if (params.skip_tso_mask && params.tso_mask_motifs) {
        error("Give either --tso_mask_motifs or --skip_tso_mask, not both")
    }
    if (!params.skip_tso_mask && !params.tso_mask_motifs) {
        error("--tso_mask_motifs is required: a CSV (motif,mismatches) for the TSO used to make the 5P libraries " +
            "(nanoPARE's Smart-seq2 TSO: assets/tso_mask_motifs_nanopare.csv). " +
            "Use --skip_tso_mask only for libraries made without template switching.")
    }

    def tso_motifs = params.skip_tso_mask ? [] : parseTsoMotifs(params.tso_mask_motifs)

    ch_samplesheet = channel.fromList(
        parseSamplesheet(samplesheetToList(params.input, "${projectDir}/assets/schema_input.json"))
    )
    ch_samplesheet.view { meta, _reads -> "library: ${meta.id} (${meta.condition}, ${meta.single_end ? 'SE' : 'PE'})" }

    // 0. Reference preparation
    PREPARE_GENOME (
        file(params.fasta, checkIfExists: true),
        file(params.gtf ?: params.gff, checkIfExists: true),
        params.star_index ? file(params.star_index, checkIfExists: true) : null,
        tso_motifs
    )

    // 1-2. Trimming, alignment, UMI dedup
    PREPROCESSING ( ch_samplesheet )
    ALIGNMENT ( PREPROCESSING.out.reads, PREPARE_GENOME.out.star_index, PREPARE_GENOME.out.gtf, PREPARE_GENOME.out.table )

    // 3. 5' end and cap counts
    DEGRSEQ_ENDCOUNTS ( ALIGNMENT.out.bam.map { meta, bam -> [ meta, bam, meta.library ] }, PREPARE_GENOME.out.fasta.join(PREPARE_GENOME.out.fai).first() ) // join gives a queue channel

    // 4. TSO mask, scale factor, features per sample
    FEATURE_CALLING (
        DEGRSEQ_ENDCOUNTS.out.ends,
        DEGRSEQ_ENDCOUNTS.out.cap,
        PREPARE_GENOME.out.tso_mask,
        PREPARE_GENOME.out.table,
        PREPARE_GENOME.out.sizes,
        params.skip_tso_mask
    )

    // 5. Replicable features, capped / noncapped, classes per condition
    CLASSIFICATION (
        FEATURE_CALLING.out.features,
        FEATURE_CALLING.out.masked,
        PREPARE_GENOME.out.sizes,
        PREPARE_GENOME.out.single_exon_genes,
        PREPARE_GENOME.out.terminal_exons,
        PREPARE_GENOME.out.exons_by_gene
    )

    // 6. Dominant isoforms, cap mask, transcript bedgraphs (default: TSO-masked input, compat: raw, DL-093)
    ch_capmask_input = params.nanopare_compat
        ? DEGRSEQ_ENDCOUNTS.out.ends.filter { meta, _p, _m -> meta.library == '5P' }
        : FEATURE_CALLING.out.masked.map { meta, p, m, _up, _um -> [ meta, p, m ] }
    CAP_MASKING ( CLASSIFICATION.out.sums, CLASSIFICATION.out.capped, ch_capmask_input, PREPARE_GENOME.out.table )

    // 7. Cleavage sites (optional)
    ch_cleavage_tables = channel.empty()
    if (params.srna_fasta) {
        CLEAVAGE ( CAP_MASKING.out.bedgraph, PREPARE_GENOME.out.transcriptome )
        ch_cleavage_tables = CLEAVAGE.out.tables
    }

    // 8. Results plots per condition, replicates side by side (DL-124)
    ch_plots_mqc = channel.empty()
    if (!params.skip_plots) {
        ch_plot_input = params.srna_fasta
            ? CLASSIFICATION.out.classified.join(
                ch_cleavage_tables
                    .map { meta, tables -> [ [ id: meta.condition, condition: meta.condition ], tables ] }
                    .groupTuple()
                    .map { meta, tables -> [ meta, tables.flatten() ] }
            )
            : CLASSIFICATION.out.classified.map { meta, capped, noncapped -> [ meta, capped, noncapped, [] ] }
        PLOT_RESULTS ( ch_plot_input )
        // one MultiQC table per plot, conditions as rows
        ch_plots_mqc = PLOT_RESULTS.out.mqc
            .flatMap { _meta, files -> [ files ].flatten() }
            .collectFile(keepHeader: true, sort: { f -> f.name }, storeDir: "${params.outdir}/plots") { f ->
                [ f.name.tokenize('.')[-2] + '.tsv', f ] // <condition>.feature_classes_mqc.tsv -> feature_classes_mqc.tsv
            }
    }

    // QC report (DL-118)
    ch_versions_yml = channel.topic('versions')
        .unique()
        .collect(flat: false)
        .map { rows -> versionsToYaml(rows) }
        .collectFile(name: 'rnadegradome_software_mqc_versions.yml', storeDir: "${params.outdir}/pipeline_info")

    // library cap-fraction QC (DL-078, DL-084)
    ch_cap_qc = channel.empty()
    if (!params.skip_cap_qc) {
        ch_fasta_fai = PREPARE_GENOME.out.fasta.join(PREPARE_GENOME.out.fai).first()
        DEGRSEQ_ENDCOUNTS_UNIQUE (
            ALIGNMENT.out.bam.filter { meta, _bam -> meta.library == '5P' }.map { meta, bam -> [ meta, bam, meta.library ] },
            ch_fasta_fai
        )
        CAP_QC_REGIONS (
            PREPARE_GENOME.out.table,
            [ [id: 'annotation'], file(params.gtf ?: params.gff, checkIfExists: true) ],
            PREPARE_GENOME.out.fai
        )
        ch_tracks = DEGRSEQ_ENDCOUNTS.out.ends.join(DEGRSEQ_ENDCOUNTS.out.cap)
            .join(DEGRSEQ_ENDCOUNTS_UNIQUE.out.ends.join(DEGRSEQ_ENDCOUNTS_UNIQUE.out.cap))
        CAP_FRACTION_QC ( ch_tracks, CAP_QC_REGIONS.out.regions.first() )
        ch_cap_qc = CAP_FRACTION_QC.out.row
            .map { _meta, row -> row }
            .collectFile(
                name: 'cap_fraction_mqc.tsv',
                seed: file("${projectDir}/assets/cap_fraction_mqc_header.txt", checkIfExists: true).text,
                sort: { f -> f.name },
                storeDir: "${params.outdir}/qc"
            )
    }

    if (!params.skip_multiqc) {
        GAWK_STAR_UNMAPPED (
            ALIGNMENT.out.star_log.map { _meta, log -> log }.collect().map { logs -> [ [id: 'star_unmapped'], logs, 'tsv' ] },
            file("${projectDir}/assets/awk/star_unmapped_mqc.awk", checkIfExists: true),
            false
        )
        ch_multiqc_files = channel.empty()
            .mix(PREPROCESSING.out.fastqc_zip.map { _meta, f -> f })
            .mix(PREPROCESSING.out.cutadapt_log.map { _meta, f -> f })
            .mix(PREPROCESSING.out.fastp_json.map { _meta, f -> f })
            .mix(PREPROCESSING.out.umi_log.map { _meta, f -> f })
            .mix(ALIGNMENT.out.star_log.map { _meta, f -> f })
            .mix(ALIGNMENT.out.dedup_log.map { _meta, f -> f })
            .mix(GAWK_STAR_UNMAPPED.out.output.map { _meta, f -> f })
            .mix(ch_cap_qc)
            .mix(ch_plots_mqc)
            .mix(ch_versions_yml)
            .flatten()
            .collect()
        ch_multiqc_config = [ file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true) ]
            + (params.multiqc_config ? [ file(params.multiqc_config, checkIfExists: true) ] : [])
        MULTIQC ( ch_multiqc_files.map { files -> [ [id: 'rnadegradome'], files, ch_multiqc_config, [], [], [] ] } )
    }
}
