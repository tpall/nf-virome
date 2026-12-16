include { CONCAT_BINS         } from '../modules/local/concat_bins'
include { GENOMAD_ENDTOEND    } from '../modules/nf-core/genomad/endtoend/main'
include { EXTRACT_PROVIRUSES  } from '../modules/local/extract_proviruses'
include { CONCAT_FASTAS       } from '../modules/local/concat_fastas'
include { CHECKV_ENDTOEND     } from '../modules/nf-core/checkv/endtoend/main'
include { CHECKV_TRIM         } from '../modules/local/checkv_trim'
include { SKANI_TRIANGLE      } from '../modules/nf-core/skani/triangle/main'
include { VOTU_CLUSTER        } from '../modules/local/votu_cluster'
include { EXTRACT_REPS        } from '../modules/local/extract_reps'
include { PROPHAGE_MEMBERS    } from '../modules/local/prophage_members'
include { LOCUS_MERGE         } from '../modules/local/locus_merge'
include { PHAROKKA_PHAROKKA   } from '../modules/nf-core/pharokka/pharokka/main'
include { RECOMBINASE_SCAN    } from '../modules/local/recombinase_scan'
include { ELEMENT_MACHINERY   } from '../modules/local/element_machinery'
include { ATT_CORE            } from '../modules/local/att_core'

/*
 * PROPHAGE: integrated prophages in assembled genomes, from bins to a catalogue of elements
 * with a position, a host and a verdict on whether each can still behave as a phage.
 *
 * This is not the free-virome path with a different input. A prophage is defined by a host
 * and a position, and three things follow from that and shape every stage below.
 *
 *   Boundaries decide the catalogue. geNomad over-reads an element's end by up to 6,708 bp,
 *   and CheckV's host/viral regions recover most of it: scored against a measured att core,
 *   mean absolute edge error falls from 7,593 bp to 2,272 bp. Clustering inherits that error,
 *   because two genomes calling one element with different edges do not reach the alignment
 *   fraction a species needs and become two entries. Trimming therefore runs before
 *   clustering, which is the reverse of the free-virome order, where CheckV only filters.
 *
 *   One locus can still split. Even trimmed, genomes carry different module combinations at
 *   the same position, so identity stays inside a species while alignment fraction does not.
 *   LOCUS_MERGE groups those without loosening the species boundary; see that module's script
 *   for the measured case and why single linkage is right for a position.
 *
 *   Most elements are not phages. Roughly a third carry none of the five phage functions:
 *   they are parts of their host's chromosome, cannot excise, and belong in a different column
 *   of any analysis than an element that can. ELEMENT_MACHINERY makes that call explicitly
 *   rather than leaving it to be read off a sequence by eye.
 *
 * Clustering identity defaults to 99 per cent rather than the 95 per cent species boundary.
 * An element is being used here as a marker of one integration event in one host lineage, and
 * at 95 per cent distinct integrations in related strains merge.
 */
workflow PROPHAGE {
    take:
    bins_ch            // channel: [meta, [bin fastas]]  -- one entry per sample
    genomad_db         // path
    checkv_db          // path
    pharokka_db        // path
    recombinase_hmm    // path or null
    taxonomy           // path or null: bin -> host species
    att_window         // val  (bp either side of a boundary to search for the core)
    att_min_core       // val
    att_chance_floor   // val
    min_ani            // val  (per cent identity for one element)
    min_af             // val  (per cent alignment fraction for one element)
    locus_min_ani      // val
    locus_min_af       // val
    element_prefix     // val  (element id prefix, e.g. e99)

    main:
    // One FASTA per sample, every contig prefixed with its bin id.
    CONCAT_BINS( bins_ch )

    GENOMAD_ENDTOEND( CONCAT_BINS.out.fasta, [ [id: 'genomad_db'], genomad_db ] )

    // Proviruses only: a free viral contig inside a MAG has no integration site to measure.
    EXTRACT_PROVIRUSES( GENOMAD_ENDTOEND.out.virus_fasta )

    EXTRACT_PROVIRUSES.out.count
        .map { meta, f -> f }
        .collectFile(
            name: 'provirus_counts.tsv',
            storeDir: "${params.outdir}/prophage",
            keepHeader: true,
            skip: 1
        )

    // CheckV runs once over every sample's proviruses rather than per sample: its
    // completeness estimate compares against a database, not against the other sequences in
    // the file, so one pass costs one database load instead of one per sample.
    all_proviruses = CONCAT_FASTAS(
        EXTRACT_PROVIRUSES.out.proviruses.map { meta, fa -> fa }.collect()
    ).combined

    CHECKV_ENDTOEND( all_proviruses.map { fa -> [ [id: 'proviruses'], fa ] }, checkv_db )

    CHECKV_TRIM(
        all_proviruses,
        CHECKV_ENDTOEND.out.contamination.map { meta, f -> f }
    )

    // skani on the trimmed sequences. Pairs below the species alignment fraction are kept
    // (conf/modules.config sets --min-af low for this stage), because LOCUS_MERGE needs
    // exactly the band between "not a species" and "not related".
    SKANI_TRIANGLE( CHECKV_TRIM.out.fasta.map { fa -> [ [id: 'prophage_ani'], fa ] } )
    ani = SKANI_TRIANGLE.out.triangle.map { meta, f -> f }

    VOTU_CLUSTER( CHECKV_TRIM.out.fasta, ani, min_ani, min_af )
    EXTRACT_REPS( CHECKV_TRIM.out.fasta, VOTU_CLUSTER.out.reps_ids )

    tax_ch = taxonomy ? Channel.value(file(taxonomy, checkIfExists: true))
                      : Channel.value(file("${projectDir}/assets/NO_FILE"))

    PROPHAGE_MEMBERS(
        VOTU_CLUSTER.out.clusters,
        CHECKV_TRIM.out.fasta,
        tax_ch,
        element_prefix
    )

    LOCUS_MERGE( PROPHAGE_MEMBERS.out.members, ani, locus_min_ani, locus_min_af )

    // PHROGs annotation of every copy, not only the representatives: an absence claim about
    // one copy's machinery is what the per-copy counts in ELEMENT_MACHINERY are made of.
    PHAROKKA_PHAROKKA(
        CHECKV_TRIM.out.fasta.map { fa -> [ [id: 'prophage'], fa ] },
        pharokka_db
    )

    if (recombinase_hmm) {
        RECOMBINASE_SCAN(
            CHECKV_TRIM.out.fasta,
            Channel.value(file(recombinase_hmm, checkIfExists: true))
        )
        domtbl_ch = RECOMBINASE_SCAN.out.domtbl
    } else {
        domtbl_ch = Channel.value(file("${projectDir}/assets/NO_FILE"))
    }

    ELEMENT_MACHINERY(
        PROPHAGE_MEMBERS.out.members,
        PHAROKKA_PHAROKKA.out.cds_final_merged_output.map { meta, f -> f },
        domtbl_ch
    )

    // The att core is searched in the genomes, not the catalogue: it sits in the host sequence
    // flanking the element, which a trimmed element no longer carries. This is also the step
    // that makes an empty-site assay possible, because primers at a called element edge read
    // zero -- the edge is not where recombination cut.
    ATT_CORE(
        PROPHAGE_MEMBERS.out.members,
        CONCAT_BINS.out.fasta.map { meta, fa -> fa }.collect(),
        att_window,
        att_min_core,
        att_chance_floor
    )

    emit:
    catalog    = EXTRACT_REPS.out.catalog
    trimmed    = CHECKV_TRIM.out.fasta
    trim_report = CHECKV_TRIM.out.report
    clusters   = VOTU_CLUSTER.out.clusters
    members    = PROPHAGE_MEMBERS.out.members
    loci       = LOCUS_MERGE.out.groups
    locus_summary = LOCUS_MERGE.out.summary
    machinery  = ELEMENT_MACHINERY.out.machinery
    att_cores  = ATT_CORE.out.summary
    att_candidates = ATT_CORE.out.candidates
    ani        = ani
}
