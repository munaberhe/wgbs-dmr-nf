process CALL_DMRS {
    tag "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/dmrs", mode: 'copy'

    input:
    tuple val(meta), path(target_reports), path(reference_reports)

    output:
    tuple val(meta), path("${meta.id}.dmrs.tsv"), emit: dmrs

    script:
    """
    call_dmrs.R \\
        --target "${target_reports.join(',')}" \\
        --reference "${reference_reports.join(',')}" \\
        --output ${meta.id}.dmrs.tsv \\
        --method ${params.dmr_method} \\
        --test ${params.dmr_test} \\
        --bin_size ${params.bin_size} \\
        --min_diff ${params.min_diff} \\
        --pvalue ${params.pvalue} \\
        --min_cytosines ${params.min_cytosines} \\
        --min_reads ${params.min_reads} \\
        --cores ${task.cpus}
    """
}