// Wiring: which step feeds which.

include { CHECK_SAMPLESHEET   } from '../modules/local/check_samplesheet'
include { FASTQC              } from '../modules/local/fastqc'
include { TRIMGALORE          } from '../modules/local/trimgalore'
include { BISMARK_PREPARE     } from '../modules/local/bismark_prepare'
include { BISMARK_ALIGN       } from '../modules/local/bismark_align'
include { BISMARK_DEDUPLICATE } from '../modules/local/bismark_deduplicate'
include { BISMARK_EXTRACT     } from '../modules/local/bismark_extract'
include { MULTIQC             } from '../modules/local/multiqc'
include { FIND_DMRS           } from '../subworkflows/local/find_dmrs'

workflow WGBS_DMR {
    take:
    ch_samplesheet
    ch_contrasts
    ch_fasta
    ch_genes

    main:
    // Validate first, so a typo fails in seconds and not after alignment
    CHECK_SAMPLESHEET(ch_samplesheet, ch_contrasts)

    // One item per sample: [ [id, condition], [read1, read2] ]
    ch_reads = CHECK_SAMPLESHEET.out.samples
        .splitCsv(header: true)
        .map { row ->
            def meta  = [id: row.sample, condition: row.condition]
            def reads = [file(row.fastq_1, checkIfExists: true), file(row.fastq_2, checkIfExists: true)]
            [meta, reads]
        }

    // Every library is processed separately up to the CpG report
    FASTQC(ch_reads)
    TRIMGALORE(ch_reads)
    BISMARK_PREPARE(ch_fasta)
    BISMARK_ALIGN(TRIMGALORE.out.reads, BISMARK_PREPARE.out.index)
    BISMARK_DEDUPLICATE(BISMARK_ALIGN.out.bam)
    BISMARK_EXTRACT(BISMARK_DEDUPLICATE.out.bam, BISMARK_PREPARE.out.index)

    // Shared with the CpG report route
    FIND_DMRS(BISMARK_EXTRACT.out.cpg_report, CHECK_SAMPLESHEET.out.contrasts, ch_genes)

    ch_qc = FASTQC.out.zip
        .mix(TRIMGALORE.out.log, BISMARK_ALIGN.out.report, BISMARK_DEDUPLICATE.out.report, BISMARK_EXTRACT.out.report)
        .map { _meta, files -> files }
        .collect()
    MULTIQC(ch_qc)

    emit:
    dmrs = FIND_DMRS.out.dmrs
}
