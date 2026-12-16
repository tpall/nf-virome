process FETCH_REFERENCES {
    label 'process_low'

    container 'python:3.12'

    // Serial, and paced by the script from the API key it finds: E-utilities allows 3 requests
    // a second without a key and 10 with one, and this is the step where the key earns its keep.
    maxForks 1
    errorStrategy { task.attempt <= 2 ? 'retry' : 'ignore' }
    maxRetries 2

    publishDir "${params.outdir}/prophage/references", mode: 'copy'

    input:
    path panel
    val  margin
    val  max_window

    output:
    path "reference_windows.fna", emit: windows
    path "reference_windows.tsv", emit: table

    script:
    // Windows, not genomes. The panel can run to tens of thousands of bacterial chromosomes of
    // three to five megabases each, and the question concerns a few kb per sequence: where the
    // flanks landed and what lies between them. The flank search already gave the coordinates.
    """
    set -euo pipefail
    fetch_references.py \\
        --panel ${panel} \\
        --margin ${margin} \\
        --max-window ${max_window} \\
        --out-fasta reference_windows.fna \\
        --out-table reference_windows.tsv
    """

    stub:
    """
    printf ">e99_0001|CP000001.1|1-100\\nACGT\\n" > reference_windows.fna
    printf "element\\tsubject\\twindow_start\\twindow_stop\\twindow_bp\\tstatus\\n" > reference_windows.tsv
    """
}
