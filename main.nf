#!/usr/bin/env nextflow
// Entry point: check the inputs, build the channels, start the workflow.

include { WGBS_DMR } from './workflows/wgbs_dmr'

workflow {
    main:
    // 1. INPUTS: stop early if a required parameter is missing
    ['input', 'contrasts', 'genome_fasta', 'genes_bed'].each { name ->
        if (!params[name]) {
            error("Missing required parameter: --${name}")
        }
    }

    ch_samplesheet = channel.fromPath(params.input, checkIfExists: true)
    ch_contrasts   = channel.fromPath(params.contrasts, checkIfExists: true)

    // channel.value can be read many times, so every sample can reuse these files
    ch_fasta = channel.value(file(params.genome_fasta, checkIfExists: true))
    ch_genes = channel.value(file(params.genes_bed, checkIfExists: true))

    WGBS_DMR(ch_samplesheet, ch_contrasts, ch_fasta, ch_genes)
}
