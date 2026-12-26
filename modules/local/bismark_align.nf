process BISMARK_ALIGN {
    tag "${meta.id}"
    label 'process_high'
    publishDir "${params.outdir}/alignment", mode: 'copy', pattern: '*report.txt'

    input:
    tuple val(meta), path(reads)
    path index

    output:
    tuple val(meta), path('*.bam'), emit: bam
    tuple val(meta), path('*report.txt'), emit: report

    script:
    // Bismark starts two Bowtie2 processes, so give each one half of the CPUs
    def threads = Math.max(1, task.cpus.intdiv(2))
    def bowtie  = threads > 1 ? "-p ${threads}" : ''
    """
    bismark --genome ${index} ${bowtie} --basename ${meta.id} -1 ${reads[0]} -2 ${reads[1]}
    """
}