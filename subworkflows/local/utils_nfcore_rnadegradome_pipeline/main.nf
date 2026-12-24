//
// Subworkflow with functionality specific to the nf-core/rnadegradome pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { samplesheetToList         } from 'plugin/nf-schema'
include { paramsHelp                } from 'plugin/nf-schema'
include { completionEmail           } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    input             //  string: Path to input samplesheet
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message

    main:

    ch_versions = channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //

    def before_text = ""
    def after_text = ""
    before_text = """
-\033[2m----------------------------------------------------\033[0m-
                                        \033[0;32m,--.\033[0;30m/\033[0;32m,-.\033[0m
\033[0;34m        ___     __   __   __   ___     \033[0;32m/,-._.--~\'\033[0m
\033[0;34m  |\\ | |__  __ /  ` /  \\ |__) |__         \033[0;33m}  {\033[0m
\033[0;34m  | \\| |       \\__, \\__/ |  \\ |___     \033[0;32m\\`-._,-`-,\033[0m
                                        \033[0;32m`._,._,\'\033[0m
\033[0;35m  nf-core/rnadegradome ${workflow.manifest.version}\033[0m
-\033[2m----------------------------------------------------\033[0m-
"""
    after_text = """${workflow.manifest.doi ? "\n* The pipeline\n" : ""}${workflow.manifest.doi.tokenize(",").collect { doi -> "    https://doi.org/${doi.trim().replace('https://doi.org/','')}"}.join("\n")}${workflow.manifest.doi ? "\n" : ""}
* The nf-core framework
    https://doi.org/10.1038/s41587-020-0439-x

* Software dependencies
    https://github.com/nf-core/rnadegradome/blob/master/CITATIONS.md
"""
    if (monochrome_logs) {
        before_text = before_text.replaceAll(/\033\[[0-9;]*m/, '')
    }

    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --input samplesheet.csv --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        before_text,
        after_text,
        command,
        null
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Cross-parameter checks the schema can't express
    //
    validateInputParameters()

    //
    // Create channel from input file provided through params.input
    //
    ch_samplesheet = channel.fromList(
        parseSamplesheet(samplesheetToList(input, "${projectDir}/assets/schema_input.json"))
    )
    ch_samplesheet.view { meta, _reads -> "library: ${meta.id} (${meta.condition}, ${meta.single_end ? 'SE' : 'PE'})" }

    emit:
    samplesheet = ch_samplesheet
    versions    = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.isBound() ? multiqc_reports.getVal() : [],
            )
        }

        completionSummary(monochrome_logs)

    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Check and validate pipeline parameters
//
def validateInputParameters() {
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

//
// Generate methods description for MultiQC
//
def toolCitationText() {
    def citation_text = [
            "Tools used in the workflow included:",
            params.skip_fastqc ? "" : "FastQC (Andrews 2010),",
            "cutadapt (Martin 2011),",
            params.low_complexity_filter ? "fastp (Chen et al. 2018)," : "",
            params.with_umi ? "UMI-tools (Smith et al. 2017)," : "",
            params.remove_ribo_rna ? "SortMeRNA (Kopylova et al. 2012)," : "",
            "STAR (Dobin et al. 2013),",
            "SAMtools (Danecek et al. 2021),",
            "gffread (Pertea and Pertea 2020),",
            "BEDTools (Quinlan and Hall 2010),",
            "SeqKit (Shen et al. 2016),",
            "degrseq, reimplementing nanoPARE (Schon et al. 2018),",
            params.srna_fasta ? "GSTAr (Axtell)," : "",
            "MultiQC (Ewels et al. 2016)."
        ].findAll { entry -> entry }.join(' ').trim()
    return citation_text
}

def toolBibliographyText() {
    def reference_text = [
            params.skip_fastqc ? "" : "<li>Andrews S, (2010) FastQC, URL: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/).</li>",
            "<li>Martin M. (2011). Cutadapt removes adapter sequences from high-throughput sequencing reads. EMBnet.journal, 17(1), 10-12. doi: 10.14806/ej.17.1.200</li>",
            params.low_complexity_filter ? "<li>Chen S, Zhou Y, Chen Y, Gu J. (2018). fastp: an ultra-fast all-in-one FASTQ preprocessor. Bioinformatics, 34(17), i884-i890. doi: 10.1093/bioinformatics/bty560</li>" : "",
            params.with_umi ? "<li>Smith T, Heger A, Sudbery I. (2017). UMI-tools: modeling sequencing errors in Unique Molecular Identifiers to improve quantification accuracy. Genome Research, 27(3), 491-499. doi: 10.1101/gr.209601.116</li>" : "",
            params.remove_ribo_rna ? "<li>Kopylova E, Noé L, Touzet H. (2012). SortMeRNA: fast and accurate filtering of ribosomal RNAs in metatranscriptomic data. Bioinformatics, 28(24), 3211-3217. doi: 10.1093/bioinformatics/bts611</li>" : "",
            "<li>Dobin A, et al. (2013). STAR: ultrafast universal RNA-seq aligner. Bioinformatics, 29(1), 15-21. doi: 10.1093/bioinformatics/bts635</li>",
            "<li>Danecek P, et al. (2021). Twelve years of SAMtools and BCFtools. GigaScience, 10(2), giab008. doi: 10.1093/gigascience/giab008</li>",
            "<li>Pertea G, Pertea M. (2020). GFF Utilities: GffRead and GffCompare. F1000Research, 9, 304. doi: 10.12688/f1000research.23297.2</li>",
            "<li>Quinlan AR, Hall IM. (2010). BEDTools: a flexible suite of utilities for comparing genomic features. Bioinformatics, 26(6), 841-842. doi: 10.1093/bioinformatics/btq033</li>",
            "<li>Shen W, Le S, Li Y, Hu F. (2016). SeqKit: a cross-platform and ultrafast toolkit for FASTA/Q file manipulation. PLoS One, 11(10), e0163962. doi: 10.1371/journal.pone.0163962</li>",
            "<li>Schon MA, Kellner MJ, Plotnikova A, Hofmann F, Nodine MD. (2018). NanoPARE: parallel analysis of RNA 5′ ends from low-input RNA. Genome Research, 28(12), 1931-1942. doi: 10.1101/gr.239202.118</li>",
            params.srna_fasta ? "<li>Axtell MJ. GSTAr: Generic Small RNA-Transcriptome Aligner. URL: https://github.com/MikeAxtell/GSTAr</li>" : "",
            "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics , 32(19), 3047–3048. doi: /10.1093/bioinformatics/btw354</li>"
        ].findAll { entry -> entry }.join(' ').trim()
    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = ""
    meta["tool_bibliography"] = ""

    meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    meta["tool_bibliography"] = toolBibliographyText()


    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}
