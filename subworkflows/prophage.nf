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
include { EXTRACT_FLANKS      } from '../modules/local/extract_flanks'
include { FLANK_SEARCH        } from '../modules/local/flank_search'
include { SELECT_REFERENCES   } from '../modules/local/select_references'
include { FETCH_REFERENCES    } from '../modules/local/fetch_references'
include { REFERENCE_SITES     } from '../modules/local/reference_sites'
include { EXCISION            } from './excision'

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
    flank_search       // val  (boolean: look for the elements' sites in public sequence)
    flank_bp           // val
    min_flank_bp       // val
    flank_blast_db     // val
    flank_max_targets  // val
    flank_poll_seconds // val
    flank_min_pident   // val
    flank_min_qcov     // val
    max_references_per_element // val
    reference_margin_bp // val
    reference_max_window // val
    site_max_empty     // val
    site_carrier_tolerance // val
    excision_reads     // channel: [ meta, [ fastq_1, fastq_2 ] ]; empty disables the stage
    excision_elements  // val
    excision_snap_window // val
    excision_combined  // val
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

    // A reference panel cannot be chosen by counting: one host species holds thousands of
    // strains -- 470,418 Escherichia coli assemblies, 10,336 of them complete -- and whether a
    // strain shares an element's integration site is a property of that chromosome, not of the
    // species. So the element picks its own panel. Its flanking host sequence is the query,
    // searched remotely against that species' public sequence, and only the sequences that
    // carry both flanks are fetched afterwards. Nothing is downloaded to find out.
    if (flank_search) {
        EXTRACT_FLANKS(
            PROPHAGE_MEMBERS.out.members,
            CONCAT_BINS.out.fasta.map { meta, fa -> fa }.collect(),
            ATT_CORE.out.summary,
            ATT_CORE.out.candidates,
            flank_bp,
            min_flank_bp
        )

        // One file per host species, named after it, so each search is scoped to its own
        // species and the result files carry the species in their name.
        species_flanks = EXTRACT_FLANKS.out.flanks
            .flatten()
            .map { fa -> tuple(fa.baseName.replaceAll('_', ' '), fa) }

        FLANK_SEARCH(
            species_flanks,
            flank_blast_db,
            flank_max_targets,
            flank_poll_seconds
        )

        SELECT_REFERENCES(
            FLANK_SEARCH.out.hits.map { sp, f -> f }.collect(),
            EXTRACT_FLANKS.out.table,
            flank_min_pident,
            flank_min_qcov,
            max_references_per_element
        )
        // Only now is anything downloaded, and only the site: the span the two flanks cover
        // plus a margin, which the search already located, so a few kb instead of the few Mb a
        // bacterial chromosome weighs.
        FETCH_REFERENCES(
            SELECT_REFERENCES.out.panel,
            reference_margin_bp,
            reference_max_window
        )

        REFERENCE_SITES(
            SELECT_REFERENCES.out.panel,
            FETCH_REFERENCES.out.windows,
            FETCH_REFERENCES.out.table,
            PROPHAGE_MEMBERS.out.members,
            ATT_CORE.out.summary,
            site_max_empty,
            site_carrier_tolerance
        )

        panel_ch = SELECT_REFERENCES.out.panel
        accessions_ch = SELECT_REFERENCES.out.accessions
        sites_ch = REFERENCE_SITES.out.sites
        site_summary_ch = REFERENCE_SITES.out.summary
    } else {
        panel_ch = Channel.empty()
        accessions_ch = Channel.empty()
        sites_ch = Channel.empty()
        site_summary_ch = Channel.empty()
    }

    // Excision, when reads are given. An att core is what makes the empty and circular
    // constructs possible, so the default shortlist is the elements that have one: a circle
    // built without a core carries the core twice, a sequence that exists nowhere.
    EXCISION(
        CONCAT_BINS.out.fasta.map { meta, fa -> fa }.collect(),
        PROPHAGE_MEMBERS.out.members,
        ATT_CORE.out.summary,
        excision_reads,
        excision_elements,
        excision_snap_window,
        excision_combined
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
    reference_panel = panel_ch
    reference_accessions = accessions_ch
    reference_sites = sites_ch
    reference_site_summary = site_summary_ch
    constructs = EXCISION.out.references
    construct_meta = EXCISION.out.meta
    excision_counts = EXCISION.out.counts
    excision_summary = EXCISION.out.summary
    ani        = ani
}
