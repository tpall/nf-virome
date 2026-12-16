process LOCUS_MERGE {
    label 'process_low'

    container 'python:3.12'

    publishDir "${params.outdir}/prophage", mode: 'copy'

    input:
    path members
    path skani_ani
    val  locus_min_ani
    val  locus_min_af

    output:
    path "locus_groups.tsv",  emit: groups
    path "locus_summary.tsv", emit: summary

    script:
    """
    set -euo pipefail
    locus_merge.py \\
        --members ${members} \\
        --skani ${skani_ani} \\
        --ani ${locus_min_ani} \\
        --af ${locus_min_af} \\
        --out-groups locus_groups.tsv \\
        --out-summary locus_summary.tsv
    """

    stub:
    """
    printf "element\\tlocus\\tlocus_size\\n" > locus_groups.tsv
    printf "locus\\tn_elements\\telements\\thost_species\\tn_samples_union\\tmax_n_samples_single\\tevidence\\n" > locus_summary.tsv
    """
}
