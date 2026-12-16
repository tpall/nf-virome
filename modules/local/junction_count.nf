process JUNCTION_COUNT {
    tag "${meta.id}|${reference.baseName}"
    label 'process_low'

    container 'community.wave.seqera.io/library/bwa_htslib_samtools:83b50ff84ead50d0'

    input:
    tuple val(meta), path(bam), path(bai), path(reference)
    path  construct_meta

    output:
    path "*.counts.tsv", emit: counts

    script:
    """
    set -euo pipefail
    samtools faidx ${reference}
    junction_count.py \\
        --bam ${bam} \\
        --reference ${reference} \\
        --meta ${construct_meta} \\
        --library ${meta.id} \\
        --out ${meta.id}.${reference.baseName}.counts.tsv
    """

    stub:
    """
    printf "library\\telement\\thost_species\\tsource_sample\\telement_kb\\tflank_l_r\\tcore_len\\tj_left\\tj_right\\te_site\\tcirc\\tH_span\\tP_depth\\tH_depth\\tf_int\\tf_empty\\tf_circ\\tr_tot\\tratio\\tnote\\n" > ${meta.id}.${reference.baseName}.counts.tsv
    """
}
