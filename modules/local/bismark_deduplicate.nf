process BISMARK_DEDUPLICATE {
    tag "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/deduplicated", mode: 'copy'

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path('*.deduplicated.bam'), emit: bam
    tuple val(meta), path('*report.txt'), emit: report

    script:
    """
    deduplicate_bismark --paired --bam ${bam}
    """
}