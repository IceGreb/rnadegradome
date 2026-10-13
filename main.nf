#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    rnadegradome
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Genome-wide mapping of RNA 5′ ends and small RNA-directed cleavage sites.
    Reimplementation of nanoPARE (Schon et al. 2018, Genome Res 28:1931-1942).
----------------------------------------------------------------------------------------
*/

include { validateParameters; paramsSummaryLog } from 'plugin/nf-schema'
include { RNADEGRADOME                         } from './workflows/rnadegradome'

workflow {
    main:
    validateParameters()
    log.info paramsSummaryLog(workflow)
    RNADEGRADOME()
}
