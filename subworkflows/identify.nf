include { GENOMAD_ENDTOEND } from '../modules/nf-core/genomad/endtoend/main'
include { CHECKV_ENDTOEND  } from '../modules/nf-core/checkv/endtoend/main'
include { GENOMAD_SUMMARY  } from '../modules/local/genomad_summary'
include { FILTER_VIRUSES   } from '../modules/local/filter_viruses'

/*
 * Stage 1 (IDENTIFY): geNomad + CheckV per sample, then the length/quality filter.
 * geNomad and CheckV are nf-core modules; conf/modules.config pins their containers to the
 * published analysis and republishes their outputs in the original identify/ layout.
 */
workflow IDENTIFY {
    take:
    contigs_ch        // channel: [meta, contigs.fa.gz]
    genomad_db        // path
    checkv_db         // path
    min_length        // val
    keep_quality      // val (comma-separated string)

    main:
    GENOMAD_ENDTOEND( contigs_ch, [ [id: 'genomad_db'], genomad_db ] )
    // restore the <sample>_summary/<sample>_virus_* layout (see the module)
    GENOMAD_SUMMARY(
        GENOMAD_ENDTOEND.out.virus_fasta
            .join(GENOMAD_ENDTOEND.out.virus_summary,  by: 0)
            .join(GENOMAD_ENDTOEND.out.virus_genes,    by: 0)
            .join(GENOMAD_ENDTOEND.out.virus_proteins, by: 0)
    )
    // CheckV reads the gzipped geNomad virus FASTA directly
    CHECKV_ENDTOEND(  GENOMAD_ENDTOEND.out.virus_fasta, checkv_db )

    filter_input = CHECKV_ENDTOEND.out.viruses
        .join(CHECKV_ENDTOEND.out.proviruses,      by: 0)
        .join(CHECKV_ENDTOEND.out.quality_summary, by: 0)

    FILTER_VIRUSES( filter_input, min_length, keep_quality )

    emit:
    filtered = FILTER_VIRUSES.out.filtered
    kept_ids = FILTER_VIRUSES.out.kept_ids
    stats    = FILTER_VIRUSES.out.stats
    quality  = CHECKV_ENDTOEND.out.quality_summary
    summary  = GENOMAD_SUMMARY.out.virus_summary
    taxonomy = GENOMAD_ENDTOEND.out.taxonomy
}
