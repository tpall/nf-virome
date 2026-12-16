process BUILD_CONSTRUCTS {
    label 'process_low'

    container 'python:3.12'

    publishDir "${params.outdir}/prophage/constructs", mode: 'copy'

    input:
    path genomes
    path members
    path att_summary
    val  elements
    val  snap_window
    val  combined

    output:
    path "constructs/*.fna",     emit: references
    path "construct_meta.tsv",   emit: meta

    script:
    def att  = att_summary.name != 'NO_FILE' ? "--att-cores ${att_summary}" : ''
    def want = elements ? "--elements '${elements}'" : ''
    def one  = combined ? '--combined' : ''
    // Boundaries come from the att core where one is known: at the caller's edges the join was
    // 436 bp wrong for one family, which spliced element sequence into the "empty" contig and
    // made the empty site read zero everywhere.
    """
    set -euo pipefail
    build_constructs.py \\
        --genomes ${genomes} \\
        --members ${members} \\
        ${att} ${want} ${one} \\
        --snap-window ${snap_window} \\
        --outdir constructs \\
        --meta construct_meta.tsv
    """

    stub:
    """
    mkdir -p constructs
    printf ">e99_0001|integrated\\nACGT\\n>e99_0001|empty\\nACGT\\n>e99_0001|circular\\nACGT\\n>e99_0001|host\\nACGT\\n" > constructs/e99_0001.fna
    printf "element\\treference\\thost_species\\tsource_sample\\tsource_bin\\tsource_contig\\tstart\\tend\\telement_bp\\tflank_l\\tflank_r\\thost_contig\\thost_start\\thost_end\\thost_choice\\tatt_core\\tcore_len\\tcalled_start\\tcalled_end\\tcirc_anchor\\thas_empty\\n" > construct_meta.tsv
    printf "e99_0001\\te99_0001\\tEnterococcus faecalis\\tA\\tb1\\tc1\\t2001\\t39207\\t37207\\t2000\\t2000\\tc1\\t50000\\t54999\\tsame contig, downstream\\tAATTTCAGATGGGGAGTGG\\t19\\t2001\\t39207\\t2000\\tyes\\n" >> construct_meta.tsv
    """
}
