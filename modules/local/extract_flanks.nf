process EXTRACT_FLANKS {
    label 'process_low'

    container 'python:3.12'

    publishDir "${params.outdir}/prophage/flanks", mode: 'copy'

    input:
    path members
    path genomes
    path att_summary
    path att_candidates
    val  flank_bp
    val  min_flank_bp

    output:
    path "flanks/*.fna",     emit: flanks
    path "flank_table.tsv",  emit: table

    script:
    def att = att_summary.name != 'NO_FILE' && att_candidates.name != 'NO_FILE' ?
        "--att-cores ${att_summary} --att-candidates ${att_candidates}" : ''
    """
    set -euo pipefail
    extract_flanks.py \\
        --members ${members} \\
        --genomes ${genomes} \\
        ${att} \\
        --flank-bp ${flank_bp} \\
        --min-flank-bp ${min_flank_bp} \\
        --outdir flanks \\
        --out-table flank_table.tsv
    """

    stub:
    """
    mkdir -p flanks
    printf ">e99_0001_L\\nACGT\\n>e99_0001_R\\nACGT\\n" > flanks/Enterococcus_faecalis.fna
    printf "element\\tspecies\\tseq_name\\tbin\\tcontig\\tflank_from\\tcore_len\\tleft_bp\\tright_bp\\tboth_usable\\n" > flank_table.tsv
    """
}
