process ELEMENT_MACHINERY {
    label 'process_low'

    container 'python:3.12'

    publishDir "${params.outdir}/prophage", mode: 'copy'

    input:
    path members
    path pharokka_cds
    path domtbl

    output:
    path "element_machinery.tsv", emit: machinery

    script:
    def dom_arg = domtbl.name != 'NO_FILE' ? "--domtbl ${domtbl}" : ''
    """
    set -euo pipefail
    element_machinery.py \\
        --members ${members} \\
        --pharokka ${pharokka_cds} \\
        ${dom_arg} \\
        --out element_machinery.tsv
    """

    stub:
    """
    printf "element\\thost_species\\tcopies\\tcopies_annotated\\tintegrase\\texcisionase\\tterminase\\tcapsid\\tlysis\\ttier\\n" > element_machinery.tsv
    """
}
