#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { sc_synlineage } from './workflows/sc_synlineage.nf'

workflow {
    sc_synlineage()
}