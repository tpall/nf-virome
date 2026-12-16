#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { IDENTIFY     } from './subworkflows/identify'
include { CLUSTER      } from './subworkflows/cluster'
include { QUANTIFY     } from './subworkflows/quantify'
include { HOST_COUPLE  } from './subworkflows/host_couple'
include { HOST_IPHOP   } from './subworkflows/host_iphop'
include { SUMMARIZE    } from './subworkflows/summarize'
include { LIFESTYLE    } from './subworkflows/lifestyle'
include { CHARACTERIZE } from './subworkflows/characterize'
include { PROPHAGE     } from './subworkflows/prophage'
include { SCREEN       } from './subworkflows/screen'
include { validateParameters } from 'plugin/nf-schema'

// Two entry points: --samplesheet runs the full discovery pipeline (Stages 1-6, plus
// CHARACTERIZE with --characterize); --catalog runs CHARACTERIZE alone on an existing
// phage catalogue, so a catalogue built elsewhere can be characterised the same way.
workflow {
    validateParameters()   // --help is answered by nf-schema (validation.help in nextflow.config)

    def given = [ samplesheet: params.samplesheet, catalog: params.catalog,
                  bins: params.bins, screen_runs: params.screen_runs ]
                    .findAll { k, v -> v }.keySet()
    if (given.size() > 1) {
        error "Give exactly one of --samplesheet (full pipeline), --catalog (characterisation only), --bins (prophages in assembled genomes) or --screen_runs (carriage of a known panel in another cohort); got: ${given.join(', ')}"
    }
    if (params.catalog) {
        CHARACTERIZE_CATALOG(Channel.value(file(params.catalog, checkIfExists: true)))
    } else if (params.bins) {
        PROPHAGE_BINS()
    } else if (params.screen_runs) {
        SCREEN_COHORT()
    } else if (params.samplesheet) {
        VIROME()
    } else {
        error "Missing input: --samplesheet (CSV with: sample, contigs, reads_1, reads_2, bins_dir, single_end), --catalog (phage FASTA), --bins (CSV with: sample, bins_dir) or --screen_runs (CSV with: run, fastq_1, fastq_2, base_count)"
    }
}

workflow CHARACTERIZE_CATALOG {
    take:
    catalog

    main:
    CHARACTERIZE(
        catalog,
        file(params.genomad_db, checkIfExists: true),
        file(params.checkv_db,  checkIfExists: true),
        params.pharokka_db ? file(params.pharokka_db, checkIfExists: true) : null,
        params.rfam_db     ? file(params.rfam_db,     checkIfExists: true) : null,
        params.characterize_quality,
        params.rfam_chunk_size
    )
}

// Carriage of a panel of known elements in a cohort whose reads live in a public archive.
// The sheet carries a run and its reads; every other column a cohort has -- infant, day of life,
// case status, day of onset -- stays in that cohort's own sheet and is joined to these tables on
// read, so the screen holds no second copy of a clinical table to go stale against the first.
workflow SCREEN_COHORT {
    main:
    runs = Channel
        .fromPath(params.screen_runs, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            if (!row.run || !row.fastq_1) {
                error "${params.screen_runs}: every row needs run and fastq_1; got ${row}"
            }
            // Reads may be local paths or URLs; Nextflow stages either into the task that
            // measures them, which is what keeps a cohort's reads from outliving their tasks.
            def r1 = file(row.fastq_1)
            def r2 = row.fastq_2 ? file(row.fastq_2) : null
            [ [ id: row.run, single_end: !r2, base_count: (row.base_count ?: 0) as long ],
              r2 ? [ r1, r2 ] : [ r1 ] ]
        }

    SCREEN(
        runs,
        file(params.screen_panel, checkIfExists: true),
        params.screen_replicon ? file(params.screen_replicon, checkIfExists: true)
                               : file("${projectDir}/assets/NO_FILE", checkIfExists: true),
        params.screen_target_pairs,
        params.screen_ori,
        params.screen_ter,
        params.screen_min_breadth
    )
}

workflow PROPHAGE_BINS {

    // --bins is a CSV with sample and bins_dir. Bins are scoped to the <sample>_bin<N> files
    // the row owns, for the two reasons spelled out at Stage 4 in VIROME below: bin names
    // repeat verbatim across assembly runs, and a bins_dir usually also holds bins for
    // samples outside this sheet.
    bins_ch = Channel
        .fromPath(params.bins, checkIfExists: true)
        .splitCsv(header: true)
        .map { row -> tuple(row.sample, row.bins_dir) }
        .filter { id, d -> d != null && d.toString().trim() != '' }
        .unique()
        .map { id, d ->
            def dir = file(d, checkIfExists: true)
            def prefix = "${id}_bin"
            def found = dir.list()
                .findAll { fn ->
                    def base = fn
                    if (base.endsWith('.gz')) base = base.substring(0, base.length() - 3)
                    def dot = base.lastIndexOf('.')
                    if (dot < 0) return false
                    if (!(base.substring(dot) in ['.fa', '.fasta', '.fna'])) return false
                    base = base.substring(0, dot)
                    if (!base.startsWith(prefix)) return false
                    return base.substring(prefix.length()).isInteger()
                }
                .collect { dir.resolve(it) }
            [ [ id: id ], found ]
        }
        .filter { meta, found -> found.size() > 0 }

    // An empty channel here would run the whole subworkflow on nothing and still report
    // success, which is how a bin-name bug once hid an entire stage.
    bins_ch = bins_ch.ifEmpty {
        error "No bin FASTA matched <sample>_bin<N> in any bins_dir of ${params.bins}. Check the sheet's bins_dir column and the bin naming."
    }

    // Excision needs reads, which the --bins entry point does not otherwise take: the
    // genomes say where an element sits, only the reads say whether it has left.
    excision_reads = params.excision_reads
        ? Channel.fromPath(params.excision_reads, checkIfExists: true)
            .splitCsv(header: true)
            .map { row ->
                def r2 = row.fastq_2 ? file(row.fastq_2, checkIfExists: true) : null
                [ [ id: row.sample, single_end: !r2 ],
                  r2 ? [ file(row.fastq_1, checkIfExists: true), r2 ]
                     : [ file(row.fastq_1, checkIfExists: true) ] ]
            }
        : Channel.empty()

    PROPHAGE(
        bins_ch,
        file(params.genomad_db,  checkIfExists: true),
        file(params.checkv_db,   checkIfExists: true),
        file(params.pharokka_db, checkIfExists: true),
        params.recombinase_hmm,
        params.bin_taxonomy,
        params.att_window,
        params.att_min_core,
        params.att_chance_floor,
        params.flank_search,
        params.flank_bp,
        params.min_flank_bp,
        params.flank_blast_db,
        params.flank_max_targets,
        params.flank_poll_seconds,
        params.flank_min_pident,
        params.flank_min_qcov,
        params.max_references_per_element,
        params.reference_margin_bp,
        params.reference_max_window,
        params.site_max_empty,
        params.site_carrier_tolerance,
        excision_reads,
        params.excision_elements,
        params.excision_snap_window,
        params.excision_combined,
        params.element_min_ani,
        params.element_min_af,
        params.locus_min_ani,
        params.locus_min_af,
        params.element_prefix
    )
}

workflow VIROME {

    // Per-sample manifest channel.
    // Required columns: sample, contigs, reads_1.
    // Optional: reads_2 (paired-end), bins_dir (host coupling), single_end ("true"/"false").
    samplesheet_ch = Channel
        .fromPath(params.samplesheet, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            def meta = [
                id         : row.sample,
                single_end : Boolean.parseBoolean((row.single_end ?: 'false').toString().trim())
            ]
            [ meta, row ]
        }

    contigs_ch = samplesheet_ch.map { meta, row ->
        [ meta, file(row.contigs, checkIfExists: true) ]
    }

    reads_ch = samplesheet_ch.map { meta, row ->
        def reads = meta.single_end ?
            [ file(row.reads_1, checkIfExists: true) ] :
            [ file(row.reads_1, checkIfExists: true),
              file(row.reads_2, checkIfExists: true) ]
        [ meta, reads ]
    }

    // Stage 1: per-sample geNomad + CheckV + length/quality filter.
    IDENTIFY(
        contigs_ch,
        file(params.genomad_db, checkIfExists: true),
        file(params.checkv_db,  checkIfExists: true),
        params.min_length,
        params.keep_quality
    )

    // Concatenated per-sample identification stats.
    IDENTIFY.out.stats
        .map { meta, f -> f }
        .collectFile(
            name: 'identify_stats.tsv',
            storeDir: "${params.outdir}/identify",
            keepHeader: true,
            skip: 1
        )

    // Stage 2: cluster filtered viruses across all samples into a vOTU catalog.
    CLUSTER(
        IDENTIFY.out.filtered,
        params.votu_min_ani,
        params.votu_min_af
    )

    // Stage 3: quantify by mapping reads back to the catalog.
    QUANTIFY(
        reads_ch,
        CLUSTER.out.catalog,
        params.coverm_min_covered_fraction,
        params.coverm_min_read_pid
    )

    // Stage 4: host coupling via CRISPR-spacers from existing MAGs.
    // Each unique bins_dir from the samplesheet contributes its bin FASTAs.
    // Bins are typically gzipped — minced will decompress on the fly.
    // Skip the stage entirely if --skip_host_couple is set, or if no
    // bins_dir column exists / all rows omit it.
    if (!params.skip_host_couple) {
        // Scope bins by the (sample, bins_dir) PAIR, not by directory alone.
        // Two reasons, both load-bearing:
        //   1. Bin names repeat verbatim across assembly runs (<sample>_bin<N>), so a
        //      cohort that spans folders collides. sajased does: 41 samples live in
        //      sajased-aftekas and 8 in sajased-repair after the R1/R2 mis-pairing
        //      repair, and the old folder still holds the 8 stale bins. Globbing whole
        //      directories fed 410 duplicate basenames into BUILD_SPACER_DB, which
        //      fails outright on the name collision.
        //   2. A bins_dir also holds bins for samples that are NOT in this samplesheet
        //      (e.g. curated_metagenomic contributes 4621 bins but only 2590 belong to
        //      cohort samples), so directory globbing silently widened the spacer
        //      database beyond the cohort.
        // Keeping only <sample>_bin<N> files owned by that row fixes both.
        bins_ch = samplesheet_ch
            .map { meta, row -> tuple(meta.id, row.bins_dir) }
            .filter { id, d -> d != null && d.toString().trim() != '' }
            .unique()
            .flatMap { id, d ->
                def dir = file(d, checkIfExists: true)
                // Plain string matching, deliberately: a slashy regex ending in `$/`
                // does not compile under the Nextflow v2 parser.
                def prefix = "${id}_bin"
                dir.list()
                   .findAll { fn ->
                       def base = fn
                       if (base.endsWith('.gz')) base = base.substring(0, base.length() - 3)
                       def dot = base.lastIndexOf('.')
                       if (dot < 0) return false
                       if (!(base.substring(dot) in ['.fa', '.fasta', '.fna'])) return false
                       base = base.substring(0, dot)
                       if (!base.startsWith(prefix)) return false
                       def n = base.substring(prefix.length())
                       // n.isInteger(), NOT `n.every { it in '0123456789' }`:
                       // Groovy's `in` on a String is String.isCase, i.e. equality,
                       // so the digit test silently rejected every bin and the whole
                       // host-coupling stage vanished from a run that still reported
                       // success. Checked 2026-09-08.
                       return n.isInteger()
                   }
                   .collect { dir.resolve(it) }
            }

        // An empty bins channel would skip host coupling entirely while the run
        // still reports success, which is exactly how the isCase bug above hid.
        bins_ch = bins_ch.ifEmpty {
            error "Host coupling is enabled but no bin FASTA matched <sample>_bin<N> in any bins_dir. Check the samplesheet's bins_dir column and the bin naming."
        }

        HOST_COUPLE(
            bins_ch,
            CLUSTER.out.catalog
        )
    }

    // Stage 4b (HOST_IPHOP): integrated host prediction (CRISPR + blast +
    // k-mer/codon-usage RF) for broad, calibrated host calls beyond the exact
    // spacers of Stage 4. Optional — runs only when --iphop_db is set. Point it
    // at an add_to_db-augmented db (bin/build_iphop_db.sh) to resolve hosts onto
    // the cohort's own MAGs.
    if (params.iphop_db) {
        HOST_IPHOP(
            CLUSTER.out.catalog,
            file(params.iphop_db, checkIfExists: true)
        )
    }

    // Stage 5 (LIFESTYLE): temperate/virulent prediction on the vOTU catalog
    // representatives with PhaTYP (PhaBOX2). Optional — runs only when the
    // --phabox_db is set. Replaces the earlier R-side provirus-suffix proxy.
    if (params.phabox_db) {
        LIFESTYLE(
            CLUSTER.out.catalog,
            file(params.phabox_db, checkIfExists: true)
        )
    }

    // Stage 6 (SUMMARIZE): join external DRAM-v (tpall/DRAM -r dev --use_dramv)
    // AMG annotations to the CoverM quantification. DRAM-v runs separately
    // against ${outdir}/cluster/votu_catalog.fa; this stage skips gracefully
    // (warning, no failure) until its two output tables exist, so a first pass
    // runs discovery and a `-resume` pass after DRAM-v fires the AMG summary.
    def dramv_ann = params.dramv2_annotations ?:
        (params.dramv2_outdir ? "${params.dramv2_outdir}/ANNOTATE/annotations_with_flags.tsv" : null)
    def dramv_sum = params.dramv2_summary ?:
        (params.dramv2_outdir ? "${params.dramv2_outdir}/SUMMARIZE/summarized_genomes.tsv" : null)

    SUMMARIZE(
        QUANTIFY.out.long_table,
        dramv_ann,
        dramv_sum
    )

    // CHARACTERIZE (optional): genome structure of the vOTU catalogue, as --catalog mode.
    if (params.characterize) {
        CHARACTERIZE_CATALOG(CLUSTER.out.catalog)
    }
}
