process BISMARK_EXTRACT {
    tag "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/methylation", mode: 'copy'

    input:
    tuple val(meta), path(bam)
    path index

    output:
    tuple val(meta), path("${meta.id}.CpG_report.txt.gz"), emit: cpg_report
    tuple val(meta), path('*.bismark.cov.gz'), emit: coverage
    tuple val(meta), path('*splitting_report.txt'), emit: report

    script:
    """
    bismark_methylation_extractor \\
        --paired-end --no_overlap --gzip \\
        --bedGraph --cytosine_report \\
        --genome_folder "\$PWD/${index}" \\
        ${bam}
    mv *CpG_report.txt.gz ${meta.id}.CpG_report.txt.gz
    """
}
