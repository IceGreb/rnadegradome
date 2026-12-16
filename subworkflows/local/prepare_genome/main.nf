/*
    PREPARE_GENOME: reference files used by all later sections
    Replaces nanoPARE_setup.sh (steps 1-5)
*/

include { GFFREAD as GFFREAD_GTF                     } from '../../../modules/nf-core/gffread/main'
include { GFFREAD as GFFREAD_TRANSCRIPTOME           } from '../../../modules/nf-core/gffread/main'
include { SAMTOOLS_FAIDX                             } from '../../../modules/nf-core/samtools/faidx/main'
include { STAR_GENOMEGENERATE                        } from '../../../modules/nf-core/star/genomegenerate/main'
include { SEQKIT_LOCATE                              } from '../../../modules/local/seqkit_locate/main'
include { BEDTOOLS_SORT as BEDTOOLS_SORT_MASK        } from '../../../modules/nf-core/bedtools/sort/main'
include { GFFREAD as GFFREAD_TABLE                   } from '../../../modules/nf-core/gffread/main'
include { GAWK as GAWK_EXONS                         } from '../../../modules/nf-core/gawk/main'
include { GAWK as GAWK_TERMINAL_EXONS                } from '../../../modules/nf-core/gawk/main'
include { BEDTOOLS_SORT as BEDTOOLS_SORT_EXONS       } from '../../../modules/nf-core/bedtools/sort/main'
include { BEDTOOLS_SORT as BEDTOOLS_SORT_TERMINAL    } from '../../../modules/nf-core/bedtools/sort/main'
include { BEDTOOLS_MERGE as BEDTOOLS_MERGE_EXONS     } from '../../../modules/nf-core/bedtools/merge/main'
include { BEDTOOLS_MERGE as BEDTOOLS_MERGE_TERMINAL  } from '../../../modules/nf-core/bedtools/merge/main'
include { GAWK as GAWK_SINGLE_EXON_GENES             } from '../../../modules/nf-core/gawk/main'

workflow PREPARE_GENOME {
    take:
    fasta           // file: genome FASTA
    annotation      // file: GTF or GFF3
    star_index      // file or null: pre-built STAR index directory
    tso_mask_motifs // file: CSV with columns motif,mismatches; [] with --skip_tso_mask

    main:
    ch_fasta = channel.value([ [id: fasta.baseName], fasta ])

    // 1. Chromosome sizes (.fai, .sizes) -- nanoPARE length.table
    SAMTOOLS_FAIDX ( ch_fasta.map { meta, fa -> [ meta, fa, [] ] }, true )

    // Annotation normalised to GTF: standard gene_id / transcript_id for all consumers
    GFFREAD_GTF ( channel.value([ [id: annotation.baseName], annotation ]), [] )
    ch_gtf = GFFREAD_GTF.out.gtf

    // 2. STAR index (skipped when --star_index is given)
    if (star_index) {
        ch_star_index = channel.value([ [id: 'star'], star_index ])
    } else {
        STAR_GENOMEGENERATE ( ch_fasta, ch_gtf )
        ch_star_index = STAR_GENOMEGENERATE.out.index
    }

    // 3. TSO strand-invasion mask: one seqkit call per mismatch level, then merged and sorted
    ch_tso_mask = channel.empty()
    if (tso_mask_motifs) {
        ch_motif_groups = channel.fromPath(tso_mask_motifs)
            .splitCsv(header: true)
            .map { row -> [ row.mismatches as Integer, row.motif ] }
            .groupTuple()
        SEQKIT_LOCATE (
            ch_fasta.combine(ch_motif_groups).map { meta, fa, mm, motifs ->
                [ meta + [mismatches: mm], fa, motifs.join(',') ]
            }
        )
        ch_mask_unsorted = SEQKIT_LOCATE.out.bed
            .map { _meta, bed -> bed }
            .collectFile(name: "tso_mask.unsorted.bed", sort: { f -> f.name })
            .combine(ch_fasta)
            .map { bed, meta, _fa -> [ meta, bed ] }
        BEDTOOLS_SORT_MASK ( ch_mask_unsorted, [] )
        ch_tso_mask = BEDTOOLS_SORT_MASK.out.sorted
    }

    // 4. Transcriptome FASTA
    GFFREAD_TRANSCRIPTOME ( ch_gtf, fasta )

    // 5. Annotation classes: gffread transcript table → exon BEDs (awk) → sort/merge per strand → single-exon genes (awk)
    GFFREAD_TABLE ( ch_gtf, [] )
    ch_table = GFFREAD_TABLE.out.gffread_gff.map { meta, table -> [ meta, table, 'bed' ] }
    GAWK_EXONS          ( ch_table, file("${projectDir}/assets/awk/gffread_table_to_exons.awk", checkIfExists: true), false )
    GAWK_TERMINAL_EXONS ( ch_table, file("${projectDir}/assets/awk/gffread_table_to_terminal_exons.awk", checkIfExists: true), false )
    BEDTOOLS_SORT_EXONS    ( GAWK_EXONS.out.output, [] )
    BEDTOOLS_SORT_TERMINAL ( GAWK_TERMINAL_EXONS.out.output, [] )
    BEDTOOLS_MERGE_EXONS    ( BEDTOOLS_SORT_EXONS.out.sorted )
    BEDTOOLS_MERGE_TERMINAL ( BEDTOOLS_SORT_TERMINAL.out.sorted )
    GAWK_SINGLE_EXON_GENES (
        BEDTOOLS_MERGE_EXONS.out.bed.map { meta, bed -> [ meta, bed, 'bed' ] },
        file("${projectDir}/assets/awk/single_exon_genes.awk", checkIfExists: true),
        false
    )

    emit:
    fasta             = ch_fasta                          // [ meta, fasta ]
    fai               = SAMTOOLS_FAIDX.out.fai            // [ meta, fai ]
    sizes             = SAMTOOLS_FAIDX.out.sizes          // [ meta, sizes ]
    gtf               = ch_gtf                            // [ meta, gtf ]
    star_index        = ch_star_index                     // [ meta, dir ]
    tso_mask          = ch_tso_mask                       // [ meta, bed ]; empty with --skip_tso_mask
    transcriptome     = GFFREAD_TRANSCRIPTOME.out.gffread_fasta // [ meta, fasta ]
    exons_by_gene     = BEDTOOLS_MERGE_EXONS.out.bed      // [ meta, bed ]
    terminal_exons    = BEDTOOLS_MERGE_TERMINAL.out.bed   // [ meta, bed ]
    single_exon_genes = GAWK_SINGLE_EXON_GENES.out.output // [ meta, bed ]
    table             = GFFREAD_TABLE.out.gffread_gff     // [ meta, transcript table ] (+ @covlen,@cdslen)
}
