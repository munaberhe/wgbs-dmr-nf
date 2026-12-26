process TRIMGALORE {
    tag "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/trimming", mode: 'copy', pattern: '*report.txt'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path('*_val_{1,2}.fq.gz'), emit: reads
    tuple val(meta), path('*report.txt'), emit: log

    script:
    """
    trim_galore --paired --gzip --cores ${task.cpus} --basename ${meta.id} ${reads}
    """
}