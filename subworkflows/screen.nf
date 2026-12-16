include { SCREEN_PREPARE_REFS } from '../modules/local/screen_prepare_refs'
include { SCREEN_RUN          } from '../modules/local/screen_run'
include { SCREEN_COLLECT      } from '../modules/local/screen_collect'

workflow SCREEN {
    take:
    runs          // channel: [ meta(id, base_count), [ fastq_1, fastq_2 ] ] -- paths or URLs
    panel         // path: the elements to screen for, one record each
    replicon      // path: a closed chromosome for the replication gradient, or NO_FILE
    target_pairs  // val
    ori           // val: "start-end" on the replicon, or ''
    ter           // val: "start-end" on the replicon, or ''
    min_breadth   // val: percent covered for carriage

    main:
    ch_versions = Channel.empty()

    // Indexed once and staged into every run's task. Four cohort screens were hand-copied from
    // one another precisely around this step, and they agreed only by being copies.
    SCREEN_PREPARE_REFS(panel, replicon)
    ch_versions = ch_versions.mix(SCREEN_PREPARE_REFS.out.versions)

    // One task per run does the fetching and the measuring, so the reads never outlive it. See
    // the module for why that matters more here than process granularity does.
    SCREEN_RUN(runs, SCREEN_PREPARE_REFS.out.refs, target_pairs, ori, ter)
    ch_versions = ch_versions.mix(SCREEN_RUN.out.versions.first())

    // Collected only after every run, because the carriage call is made on these tables rather
    // than per run: the reads are gone by then, so a threshold set here stays revisable.
    SCREEN_COLLECT(
        SCREEN_RUN.out.breadth.map { _m, f -> f }.collect(),
        SCREEN_RUN.out.breadth_sub.map { _m, f -> f }.collect(),
        SCREEN_RUN.out.replication.map { _m, f -> f }.collect().ifEmpty([]),
        min_breadth
    )
    ch_versions = ch_versions.mix(SCREEN_COLLECT.out.versions)

    emit:
    breadth     = SCREEN_COLLECT.out.breadth
    breadth_sub = SCREEN_COLLECT.out.breadth_sub
    summary     = SCREEN_COLLECT.out.summary
    subsamples  = SCREEN_RUN.out.subsample
    versions    = ch_versions
}
