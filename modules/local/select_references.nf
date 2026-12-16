process SELECT_REFERENCES {
    label 'process_low'

    container 'python:3.12'

    publishDir "${params.outdir}/prophage", mode: 'copy'

    input:
    path hits
    path flank_table
    val  min_pident
    val  min_qcov
    val  max_per_element

    output:
    path "reference_panel.tsv",       emit: panel
    path "reference_accessions.txt",  emit: accessions

    script:
    """
    set -euo pipefail
    select_references.py \\
        --hits ${hits} \\
        --flank-table ${flank_table} \\
        --min-pident ${min_pident} \\
        --min-qcov ${min_qcov} \\
        --max-per-element ${max_per_element} \\
        --out reference_panel.tsv \\
        --out-accessions reference_accessions.txt
    """

    stub:
    """
    printf "element\\tspecies\\tsubject\\tsides_hit\\tboth_flanks\\tmin_pident\\tmin_qcov\\trank\\tn_candidates\\tselected\\tleft_sstart\\tleft_send\\tright_sstart\\tright_send\\tstitle\\n" > reference_panel.tsv
    : > reference_accessions.txt
    """
}
