process BISMARK_PREPARE {
    label 'process_high'

    input:
    path fasta

    output:
    path 'bismark_index', emit: index

    script:
    """
    mkdir bismark_index
    cp -L ${fasta} bismark_index/genome.fa
    bismark_genome_preparation --bowtie2 bismark_index
    """
}