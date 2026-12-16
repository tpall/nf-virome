process CHECKV_TRIM {
    label 'process_low'

    container 'python:3.12'

    publishDir "${params.outdir}/prophage", mode: 'copy'

    input:
    path proviruses
    path contamination

    output:
    path "proviruses_trimmed.fna", emit: fasta
    path "trim_report.tsv",        emit: report

    script:
    """
    set -euo pipefail
    checkv_trim.py \\
        --fasta ${proviruses} \\
        --contamination ${contamination} \\
        --out-fasta proviruses_trimmed.fna \\
        --out-table trim_report.tsv
    """

    stub:
    """
    printf ">stub_bin1~k141_1|provirus_1_100\\nACGT\\n" > proviruses_trimmed.fna
    printf "seq_name\\tcontig\\told_start\\told_end\\told_len\\tnew_start\\tnew_end\\tnew_len\\ttrimmed_bp\\tverdict\\n" > trim_report.tsv
    """
}
