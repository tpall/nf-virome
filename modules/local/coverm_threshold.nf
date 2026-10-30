process COVERM_THRESHOLD {
    tag "$meta.id"
    label 'process_low'

    container 'quay.io/biocontainers/seqkit:2.8.2--h9ee0642_0'   // any image with awk

    publishDir "${params.outdir}/quantify/per_sample", mode: 'copy'

    input:
    tuple val(meta), path(raw)          // nf-core COVERM_CONTIG <sample>.depth.tsv
    val  min_covered_fraction           // 0..1

    output:
    tuple val(meta), path("${meta.id}_coverage.tsv"), emit: coverage

    script:
    // CoverM rejects --min-covered-fraction > 0 when 'count' is among the methods (the count
    // estimator does not compute covered_fraction), so the raw values are collected and the
    // floor applied here; counts, TPM and covered_fraction all come from the same alignments.
    // Column layout (with -m count tpm covered_fraction):
    //   contig, "<reads> Read Count", "<reads> TPM", "<reads> Covered Fraction"
    // Count and TPM are zeroed where covered_fraction < threshold, so vOTUs that only catch a
    // stray spurious read aren't called "present".
    """
    awk -F'\\t' -v thr=${min_covered_fraction} 'BEGIN{OFS="\\t"}
        NR==1 { print "vOTU","count","tpm","covered_fraction"; next }
        {
            cf = \$4 + 0
            if (cf < thr) { print \$1, 0, 0, cf } else { print \$1, \$2, \$3, cf }
        }
    ' ${raw} > ${meta.id}_coverage.tsv
    """

    stub:
    """
    printf "vOTU\\tcount\\ttpm\\tcovered_fraction\\n" > ${meta.id}_coverage.tsv
    """
}
