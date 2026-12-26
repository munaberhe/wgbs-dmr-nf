process MULTIQC {
    publishDir "${params.outdir}/multiqc", mode: 'copy'

    input:
    path qc_files, stageAs: 'qc/*'

    output:
    path 'multiqc_report.html', emit: report
    path 'multiqc_data', emit: data

    script:
    """
    multiqc --force --filename multiqc_report.html --title "wgbs-dmr-nf" qc
    [ -d multiqc_data ] || mv multiqc_report_data multiqc_data
    """
}