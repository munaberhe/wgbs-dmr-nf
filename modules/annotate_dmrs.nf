process ANNOTATE_DMRS {
    tag "${meta.id}"
    publishDir "${params.outdir}/annotated", mode: 'copy'

    input:
    tuple val(meta), path(dmrs)
    path genes

    output:
    tuple val(meta), path("${meta.id}.annotated.tsv"), emit: dmrs

    script:
    """
    annotate_dmrs.py \\
        --dmrs ${dmrs} \\
        --genes ${genes} \\
        --output ${meta.id}.annotated.tsv \\
        --promoter-distance ${params.promoter_distance}
    """
}