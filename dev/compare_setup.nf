include { SAMTOOLS_FAIDX                       } from '../modules/nf-core/samtools/faidx/main'
include { STAR_GENOMEGENERATE                  } from '../modules/nf-core/star/genomegenerate/main'
include { GFFREAD                              } from '../modules/nf-core/gffread/main'
include { SEQKIT_LOCATE as SEQKIT_LOCATE_EXACT } from '../modules/local/seqkit_locate/main'
include { SEQKIT_LOCATE as SEQKIT_LOCATE_MM1   } from '../modules/local/seqkit_locate/main'

workflow {
    main:
    def fasta = file(params.fasta, checkIfExists: true)
    def gff   = file(params.gff,   checkIfExists: true)
    ch_fasta  = channel.of([ [id: 'genome'], fasta ])
    ch_gff    = channel.of([ [id: 'annotation'], gff ])

    SAMTOOLS_FAIDX      ( ch_fasta.map { meta, fa -> [ meta, fa, [] ] }, true )
    STAR_GENOMEGENERATE ( ch_fasta, ch_gff )
    GFFREAD             ( ch_gff, fasta )
    SEQKIT_LOCATE_EXACT ( ch_fasta.map { meta, fa -> [ meta, fa, 'GGG,CAGG,CGAG,CGGA' ] } )
    SEQKIT_LOCATE_MM1   ( ch_fasta.map { meta, fa -> [ meta, fa, 'ACGGG' ] } )
}
