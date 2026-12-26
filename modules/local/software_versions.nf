process SOFTWARE_VERSIONS {
    publishDir "${params.outdir}/pipeline_info", mode: 'copy'

    output:
    path 'software_versions.yml', emit: versions

    script:
    // sed reads to the end of its input, which avoids broken pipes under pipefail
    """
    cat > software_versions.yml <<END_VERSIONS
    pipeline: "${workflow.manifest.version}"
    git_commit: "${workflow.commitId ?: 'local'}"
    nextflow: "${workflow.nextflow.version}"
    fastqc: "\$(fastqc --version | sed 's/FastQC v//')"
    trimgalore: "\$(trim_galore --version | grep -oE '[0-9]+[.][0-9]+[.][0-9]+' | sed -n 1p)"
    bismark: "\$(bismark --version | sed -n 's/.*Version: v//p')"
    samtools: "\$(samtools --version | sed -n '1s/samtools //p')"
    r: "\$(Rscript -e 'cat(as.character(getRversion()))')"
    dmrcaller: "\$(Rscript -e 'cat(as.character(packageVersion("DMRcaller")))')"
    multiqc: "\$(multiqc --version | sed 's/.*version //')"
    END_VERSIONS

    # A blank version means a command above failed, so stop here
    if grep -q '""' software_versions.yml; then
        echo "A software version is blank" >&2
        exit 1
    fi
    """
}