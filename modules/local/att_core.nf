process ATT_CORE {
    label 'process_medium'

    container 'python:3.12'

    publishDir "${params.outdir}/prophage", mode: 'copy'

    input:
    path members
    path genomes
    val  window
    val  min_core
    val  chance_floor

    output:
    path "att_core_candidates.tsv", emit: candidates
    path "att_core_summary.tsv",    emit: summary

    script:
    // The genomes go in, not the catalogue: the core sits in the host sequence flanking the
    // element, which a trimmed element no longer carries.
    """
    set -euo pipefail
    att_core.py \\
        --members ${members} \\
        --genomes ${genomes} \\
        --window ${window} \\
        --min-core ${min_core} \\
        --chance-floor ${chance_floor} \\
        --out-candidates att_core_candidates.tsv \\
        --out-summary att_core_summary.tsv
    """

    stub:
    """
    printf "element\\tseq_name\\tbin\\tcontig\\telem_start\\telem_end\\tcore_len\\tcore\\tleft_copy_pos\\tright_copy_pos\\toffset_from_start\\toffset_from_end\\tboundary_error_bp\\tabove_chance_floor\\n" > att_core_candidates.tsv
    printf "element\\tcopies\\tcopies_searched\\tcore_len\\tcore\\tcopies_agreeing\\tmedian_boundary_error_bp\\tabove_chance_floor\\n" > att_core_summary.tsv
    """
}
