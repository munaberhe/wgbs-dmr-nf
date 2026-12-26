process CHECK_SAMPLESHEET {
    publishDir "${params.outdir}/pipeline_info", mode: 'copy'

    input:
    path samplesheet, stageAs: 'input_samples.csv'
    path contrasts, stageAs: 'input_contrasts.csv'

    output:
    path 'samplesheet.valid.csv', emit: samples
    path 'contrasts.valid.csv', emit: contrasts

    script:
    """
    check_samplesheet.py \\
        --samples ${samplesheet} \\
        --contrasts ${contrasts} \\
        --base-dir "${file(params.input).toAbsolutePath().parent}"
    """
}