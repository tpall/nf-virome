process PROPHAGE_MEMBERS {
    label 'process_low'

    container 'python:3.12'

    publishDir "${params.outdir}/prophage", mode: 'copy'

    input:
    path clusters
    path trimmed_fasta
    path taxonomy
    val  element_prefix

    output:
    path "element_members.tsv", emit: members

    script:
    def tax_arg = taxonomy.name != 'NO_FILE' ? "--taxonomy ${taxonomy}" : ''
    """
    set -euo pipefail
    prophage_members.py \\
        --clusters ${clusters} \\
        --fasta ${trimmed_fasta} \\
        --prefix ${element_prefix} \\
        ${tax_arg} \\
        --out element_members.tsv
    """

    stub:
    """
    printf "element\\tseq_name\\tbin\\tsample\\tcontig\\tstart\\tend\\tlength_bp\\thost_species\\tis_representative\\n" > element_members.tsv
    """
}
