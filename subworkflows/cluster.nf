include { CONCAT_FASTAS  } from '../modules/local/concat_fastas'
include { SKANI_TRIANGLE } from '../modules/nf-core/skani/triangle/main'
include { VOTU_CLUSTER   } from '../modules/local/votu_cluster'
include { EXTRACT_REPS   } from '../modules/local/extract_reps'

workflow CLUSTER {
    take:
    filtered_ch     // channel: [meta, filtered.fna] from IDENTIFY
    min_ani         // val  (percent)
    min_af          // val  (percent)

    main:
    // Drop meta and gather every per-sample filtered FASTA into one channel
    fastas = filtered_ch.map { meta, fa -> fa }.collect()

    CONCAT_FASTAS( fastas )
    // nf-core skani triangle with -i (each record is a genome; conf/modules.config), which
    // replaces the old split-into-one-file-per-contig step
    SKANI_TRIANGLE( CONCAT_FASTAS.out.combined.map { f -> [ [id: 'skani_ani'], f ] } )
    ani = SKANI_TRIANGLE.out.triangle.map { meta, f -> f }
    VOTU_CLUSTER(
        CONCAT_FASTAS.out.combined,
        ani,
        min_ani,
        min_af
    )
    EXTRACT_REPS( CONCAT_FASTAS.out.combined, VOTU_CLUSTER.out.reps_ids )

    emit:
    catalog  = EXTRACT_REPS.out.catalog
    clusters = VOTU_CLUSTER.out.clusters
    reps_ids = VOTU_CLUSTER.out.reps_ids
    ani      = ani
}
