process REFERENCE_SITES {
    label 'process_low'

    container 'python:3.12'

    publishDir "${params.outdir}/prophage", mode: 'copy'

    input:
    path panel
    path windows
    path window_table
    path members
    path att_summary
    val  max_empty
    val  carrier_tolerance

    output:
    path "reference_sites.tsv",         emit: sites
    path "reference_site_summary.tsv",  emit: summary

    script:
    def att = att_summary.name != 'NO_FILE' ? "--att-cores ${att_summary}" : ''
    // An empty site is the only direct read of the att core: in a carrier the core is present
    // twice and neither copy can be told from the other, and in our own bins it has to be
    // inferred from a repeat at two boundaries that are themselves uncertain.
    """
    set -euo pipefail
    reference_sites.py \\
        --panel ${panel} \\
        --windows ${windows} \\
        --window-table ${window_table} \\
        --members ${members} \\
        ${att} \\
        --max-empty ${max_empty} \\
        --carrier-tolerance ${carrier_tolerance} \\
        --out reference_sites.tsv \\
        --out-summary reference_site_summary.tsv
    """

    stub:
    """
    printf "element\\tsubject\\tspecies\\tstrand\\tgap_bp\\telement_bp\\tclass\\tgap_seq\\tcore_in_gap\\tmin_pident\\tn_candidates\\n" > reference_sites.tsv
    printf "element\\tspecies\\tn_references\\tn_carrier\\tn_empty_site\\tn_other_occupant\\tn_rearranged\\tempty_site_seq\\tempty_sites_agreeing\\tcore_confirmed\\n" > reference_site_summary.tsv
    """
}
