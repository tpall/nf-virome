include { COVERM_CONTIG     } from '../modules/nf-core/coverm/contig/main'
include { COVERM_THRESHOLD } from '../modules/local/coverm_threshold'
include { COVERM_MERGE     } from '../modules/local/coverm_merge'

workflow QUANTIFY {
    take:
    reads_ch              // channel: [meta, reads]  (reads = [r1] or [r1,r2])
    catalog               // path: votu_catalog.fa
    min_covered_fraction  // val (0..1)
    min_read_pid          // val (0..1)

    main:
    // nf-core coverm contig maps and reports count/TPM/covered fraction (arguments in
    // conf/modules.config); the covered-fraction floor is applied afterwards because CoverM
    // refuses --min-covered-fraction together with the count method
    COVERM_CONTIG( reads_ch, catalog.map { f -> [ [id: 'catalog'], f ] }, false, false, false )
    COVERM_THRESHOLD( COVERM_CONTIG.out.coverage, min_covered_fraction )

    coverages = COVERM_THRESHOLD.out.coverage.map { meta, f -> f }.collect()

    COVERM_MERGE( coverages )

    emit:
    count_matrix = COVERM_MERGE.out.count
    tpm_matrix   = COVERM_MERGE.out.tpm
    long_table   = COVERM_MERGE.out.long
}
