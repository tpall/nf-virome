include { BUILD_CONSTRUCTS } from '../modules/local/build_constructs'
include { BWA_INDEX        } from '../modules/nf-core/bwa/index/main'
include { BWA_MEM          } from '../modules/nf-core/bwa/mem/main'
include { SAMTOOLS_INDEX   } from '../modules/nf-core/samtools/index/main'
include { JUNCTION_COUNT   } from '../modules/local/junction_count'
include { EXCISION_SUMMARY } from '../modules/local/excision_summary'

workflow EXCISION {
    take:
    genomes      // path: the genomes the elements were called in
    members      // path: element_members.tsv
    att_summary  // path: att_core_summary.tsv, or NO_FILE
    reads        // channel: [ meta, [ fastq_1, fastq_2 ] ]
    elements     // val: comma-separated shortlist, or ''
    snap_window  // val
    combined     // val: one reference for every element instead of one each

    main:
    // Each element becomes four contigs -- integrated, empty, circular, host -- because
    // excision is a join and not a sequence: an integrated copy and a free circular copy give
    // the same depth over the same bases, and only the join tells them apart.
    BUILD_CONSTRUCTS(genomes, members, att_summary, elements, snap_window, combined)

    // One reference per element by default. Against a combined reference the members of a
    // mosaic family take each other's reads: one library's 34 circular reads fell to 3 under a
    // split reference, and 383 right junctions against no left ones at 2.5-fold carriage read
    // as relative cross-mapping rather than carriage.
    refs = BUILD_CONSTRUCTS.out.references
        .flatten()
        .map { f -> [ [ id: f.baseName ], f ] }

    BWA_INDEX(refs, 'bwa')

    // Every library against every reference, including libraries that do not carry the element:
    // a zero is a measurement, and dropping it makes absence indistinguishable from an element
    // the screen never tried.
    pairs = reads.combine(BWA_INDEX.out.index.join(refs))
        .map { rmeta, rfiles, refmeta, index, fasta ->
            [ [ id: rmeta.id, reference: refmeta.id ], rfiles, refmeta, index, fasta ]
        }

    BWA_MEM(
        pairs.map { m, r, _rm, _i, _f -> [ m, r ] },
        pairs.map { m, _r, rm, i, _f -> [ rm, i ] },
        pairs.map { m, _r, rm, _i, f -> [ rm, f ] },
        true
    )

    SAMTOOLS_INDEX(BWA_MEM.out.bam)

    counted = BWA_MEM.out.bam
        .join(SAMTOOLS_INDEX.out.index)
        .map { m, bam, bai -> [ m.reference, m, bam, bai ] }
        .combine(refs.map { rm, f -> [ rm.id, f ] }, by: 0)
        .map { _k, m, bam, bai, fasta -> [ m, bam, bai, fasta ] }

    JUNCTION_COUNT(counted, BUILD_CONSTRUCTS.out.meta)

    EXCISION_SUMMARY(JUNCTION_COUNT.out.counts.collect())

    emit:
    references = BUILD_CONSTRUCTS.out.references
    meta       = BUILD_CONSTRUCTS.out.meta
    counts     = EXCISION_SUMMARY.out.counts
    summary    = EXCISION_SUMMARY.out.summary
}
