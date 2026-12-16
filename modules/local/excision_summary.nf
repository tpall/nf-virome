process EXCISION_SUMMARY {
    label 'process_single'

    container 'python:3.12'

    publishDir "${params.outdir}/prophage", mode: 'copy'

    input:
    path counts

    output:
    path "excision_counts.tsv",  emit: counts
    path "excision_summary.tsv", emit: summary

    script:
    // One library showing circles is not an answer: cross-mapping produces them as readily as
    // excision does, and the library with the largest count under a combined reference gave
    // three under a split one.
    """
    set -euo pipefail
    head -1 \$(ls ${counts} | head -1) > excision_counts.tsv
    for f in ${counts}; do tail -n +2 "\$f" >> excision_counts.tsv; done
    excision_summary.py --counts ${counts} --out excision_summary.tsv
    """

    stub:
    """
    printf "library\\telement\\thost_species\\tsource_sample\\telement_kb\\tflank_l_r\\tcore_len\\tj_left\\tj_right\\te_site\\tcirc\\tH_span\\tP_depth\\tH_depth\\tf_int\\tf_empty\\tf_circ\\tr_tot\\tratio\\tnote\\n" > excision_counts.tsv
    printf "element\\thost_species\\tn_libraries\\tn_measurable\\tn_with_circles\\tmax_circles\\tmedian_f_int\\tmax_f_circ\\texcises\\tartefact_libraries\\n" > excision_summary.tsv
    """
}
