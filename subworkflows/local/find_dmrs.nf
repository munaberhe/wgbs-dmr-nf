// Shared by both routes: group reports by condition, call DMRs, annotate them.

include { CALL_DMRS         } from '../../modules/local/call_dmrs'
include { ANNOTATE_DMRS     } from '../../modules/local/annotate_dmrs'
include { SOFTWARE_VERSIONS } from '../../modules/local/software_versions'

workflow FIND_DMRS {
    take:
    ch_reports
    ch_contrasts
    ch_genes

    main:
    // Collect the replicates of each condition: [ condition, [report, report, ...] ]
    ch_by_condition = ch_reports
        .map { meta, report -> [meta.condition, report] }
        .groupTuple(sort: { a, b -> a.name <=> b.name })

    // Pair the target and reference groups for every contrast
    ch_dmr_input = ch_contrasts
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

    emit:
    dmrs = ANNOTATE_DMRS.out.dmrs
}
