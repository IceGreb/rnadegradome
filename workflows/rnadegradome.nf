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

include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_rnadegradome_pipeline'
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

workflow RNADEGRADOME {
    take:
    ch_samplesheet              // channel: [ meta, [ fastq(s) ] ] per library, from --input
    tso_motifs                  // list: [ motif, mismatches ] rows from --tso_mask_motifs ([] with --skip_tso_mask)
    multiqc_config              // string: optional extra MultiQC config
    multiqc_logo                // string: optional MultiQC logo
    multiqc_methods_description // string: optional methods description template
    outdir                      // string: output directory

    main:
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
            .collectFile(keepHeader: true, sort: { f -> f.name }, storeDir: "${outdir}/plots") { f ->
                [ f.name.tokenize('.')[-2] + '.tsv', f ] // <condition>.feature_classes_mqc.tsv -> feature_classes_mqc.tsv
            }
    }

    // Software versions (versions topic) -> MultiQC YAML
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }
    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }
    def ch_collated_versions = softwareVersionsToYAML(topic_versions.versions_file)
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name: 'nf_core_'  +  'rnadegradome_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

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
                storeDir: "${outdir}/qc"
            )
    }

    ch_multiqc_report = channel.empty()
    if (!params.skip_multiqc) {
        GAWK_STAR_UNMAPPED (
            ALIGNMENT.out.star_log.map { _meta, log -> log }.collect().map { logs -> [ [id: 'star_unmapped'], logs, 'tsv' ] },
            file("${projectDir}/assets/awk/star_unmapped_mqc.awk", checkIfExists: true),
            false
        )
        def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
        def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
        def ch_multiqc_custom_methods_description = multiqc_methods_description
            ? file(multiqc_methods_description, checkIfExists: true)
            : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
        def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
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
            .mix(ch_collated_versions)
            .mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
            .mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
            .flatten()
            .collect()
        ch_multiqc_config = [ file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true) ]
            + (multiqc_config ? [ file(multiqc_config, checkIfExists: true) ] : [])
        ch_multiqc_logo = multiqc_logo ? file(multiqc_logo, checkIfExists: true) : []
        MULTIQC ( ch_multiqc_files.map { files -> [ [id: 'rnadegradome'], files, ch_multiqc_config, ch_multiqc_logo, [], [] ] } )
        ch_multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList()
    }

    emit:
    multiqc_report = ch_multiqc_report // channel: [ /path/to/multiqc_report.html ]
}
