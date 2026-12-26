// Wiring: which step feeds which.

include { CHECK_SAMPLESHEET   } from '../modules/local/check_samplesheet'
include { FASTQC              } from '../modules/local/fastqc'
include { TRIMGALORE          } from '../modules/local/trimgalore'
include { BISMARK_PREPARE     } from '../modules/local/bismark_prepare'
include { BISMARK_ALIGN       } from '../modules/local/bismark_align'
include { BISMARK_DEDUPLICATE } from '../modules/local/bismark_deduplicate'
include { BISMARK_EXTRACT     } from '../modules/local/bismark_extract'
include { CALL_DMRS           } from '../modules/local/call_dmrs'
include { ANNOTATE_DMRS       } from '../modules/local/annotate_dmrs'
include { SOFTWARE_VERSIONS   } from '../modules/local/software_versions'
include { MULTIQC             } from '../modules/local/multiqc'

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

    // Collect the replicates of each condition: [ condition, [report, report, ...] ]
    ch_by_condition = BISMARK_EXTRACT.out.cpg_report
        .map { meta, report -> [meta.condition, report] }
        .groupTuple(sort: { a, b -> a.name <=> b.name })

    // Pair the target and reference groups for every contrast
    ch_dmr_input = CHECK_SAMPLESHEET.out.contrasts
        .splitCsv(header: true)
        .map { row -> [row.contrast, row.target, row.reference] }
        .combine(ch_by_condition)
        .filter { _contrast, target, _reference, condition, _reports -> condition == target }
        .map { contrast, _target, reference, _condition, reports -> [contrast, reference, reports] }
        .combine(ch_by_condition)
        .filter { _contrast, reference, _target_reports, condition, _reports -> condition == reference }
        .map { contrast, _reference, target_reports, _condition, reports ->
            [[id: contrast], target_reports, reports]
        }

    CALL_DMRS(ch_dmr_input)
    ANNOTATE_DMRS(CALL_DMRS.out.dmrs, ch_genes)
    SOFTWARE_VERSIONS()

    ch_qc = FASTQC.out.zip
        .mix(TRIMGALORE.out.log, BISMARK_ALIGN.out.report, BISMARK_DEDUPLICATE.out.report, BISMARK_EXTRACT.out.report)
        .map { _meta, files -> files }
        .collect()
    MULTIQC(ch_qc)

    emit:
    dmrs = ANNOTATE_DMRS.out.dmrs
}