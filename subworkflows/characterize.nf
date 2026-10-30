include { GENOMAD_ENDTOEND  } from '../modules/nf-core/genomad/endtoend/main'
include { CHECKV_ENDTOEND   } from '../modules/nf-core/checkv/endtoend/main'
include { PHAROKKA_PHAROKKA } from '../modules/nf-core/pharokka/pharokka/main'
include { INFERNAL_CMSCAN   } from '../modules/nf-core/infernal/cmscan/main'
include { GENOMAD_SUMMARY   } from '../modules/local/genomad_summary'
include { SELECT_GENOMES    } from '../modules/local/select_genomes'
include { TRANSTERMHP       } from '../modules/local/transtermhp'
include { GENOME_TRAITS     } from '../modules/local/genome_traits'

/*
 * CHARACTERIZE: genome structure of a phage catalogue. Runs on the vOTU catalogue built by
 * Stages 1-2 (--characterize) or on any external catalogue (--catalog, no samplesheet needed).
 *
 *   geNomad + CheckV on the catalogue itself -> genetic code, termini, provirus, completeness
 *   SELECT_GENOMES (CheckV class, default High-quality,Complete) -> short ids + id_map
 *   PHAROKKA     -> gene calls (pyrodigal-gv), PHROG categories, tRNA, tmRNA, CRISPR arrays
 *   TRANSTERMHP  -> Rho-independent terminators on the Pharokka CDS calls
 *   CMSCAN       -> Rfam structured ncRNAs (riboswitches, introns, ribozymes); chunked
 *   GENOME_TRAITS -> one row per catalogue sequence (catalog_traits.tsv)
 *
 * geNomad and CheckV rerun on the catalogue rather than reusing the per-sample Stage 1 calls,
 * so both entry points produce the same table from the same inputs.
 *
 * geNomad, CheckV, Pharokka and cmscan are nf-core modules; conf/modules.config pins each to
 * the container version the published analysis used and carries the tool arguments.
 */
workflow CHARACTERIZE {
    take:
    catalog             // path: catalogue FASTA
    genomad_db          // path
    checkv_db           // path
    pharokka_db         // path or null (skips Pharokka + TransTermHP)
    rfam_db             // path or null (skips the Rfam scan)
    keep_quality        // val: CheckV classes to annotate, or 'all'
    rfam_chunk          // val: genomes per cmscan task

    main:
    cat_ch = catalog.map { f -> [ [id: 'catalog'], f ] }
    GENOMAD_ENDTOEND( cat_ch, [ [id: 'genomad_db'], genomad_db ] )
    GENOMAD_SUMMARY(
        GENOMAD_ENDTOEND.out.virus_fasta
            .join(GENOMAD_ENDTOEND.out.virus_summary,  by: 0)
            .join(GENOMAD_ENDTOEND.out.virus_genes,    by: 0)
            .join(GENOMAD_ENDTOEND.out.virus_proteins, by: 0)
    )
    CHECKV_ENDTOEND(  cat_ch, checkv_db )
    quality = CHECKV_ENDTOEND.out.quality_summary.map { meta, f -> f }

    SELECT_GENOMES( catalog, quality, keep_quality )
    // nf-core modules report versions on the 'versions' topic; local modules emit versions.yml
    versions = SELECT_GENOMES.out.versions

    gff = Channel.value([])
    terminators = Channel.value([])
    if (pharokka_db) {
        PHAROKKA_PHAROKKA( SELECT_GENOMES.out.fasta.map { f -> [ [id: 'catalog'], f ] }, pharokka_db )
        gff = PHAROKKA_PHAROKKA.out.gff.map { meta, f -> f }
        TRANSTERMHP( SELECT_GENOMES.out.fasta, gff )
        terminators = TRANSTERMHP.out.terminators
        versions = versions.mix(TRANSTERMHP.out.versions)
    }

    rfam = Channel.value([])
    if (rfam_db) {
        chunks = SELECT_GENOMES.out.fasta
            .splitFasta(by: rfam_chunk, file: true)
            .map { f -> [ [id: f.baseName], f ] }
        INFERNAL_CMSCAN( chunks, [ [id: 'rfam'], rfam_db ], file("${rfam_db}/Rfam.clanin", checkIfExists: true) )
        // concatenated gzip members are one valid gzip stream
        rfam = INFERNAL_CMSCAN.out.tbl.map { meta, f -> f }
            .collectFile(name: 'rfam.tbl.gz', sort: true, storeDir: params.catalog ? params.outdir : "${params.outdir}/characterize")
    }

    GENOME_TRAITS(
        catalog,
        GENOMAD_SUMMARY.out.virus_summary.map { meta, f -> f },
        GENOMAD_SUMMARY.out.virus_genes.map { meta, f -> f },
        quality,
        SELECT_GENOMES.out.id_map,
        gff, rfam, terminators
    )

    emit:
    traits    = GENOME_TRAITS.out.traits
    rfam_hits = GENOME_TRAITS.out.rfam_hits
    versions  = versions.mix(GENOME_TRAITS.out.versions)
}
