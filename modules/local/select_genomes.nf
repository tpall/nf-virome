process SELECT_GENOMES {
    label 'process_low'

    container 'python:3.12'

    publishDir "${params.outdir}/characterize", mode: 'copy', pattern: 'id_map.tsv'

    input:
    path catalog
    path quality        // CheckV quality_summary.tsv for the catalogue
    val  keep_quality   // comma-separated CheckV classes, or 'all'

    output:
    path "selected.fna", emit: fasta
    path "id_map.tsv",   emit: id_map
    path "versions.yml", emit: versions

    script:
    """
    select_genomes.py ${catalog} ${quality} "${keep_quality}"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    printf ">gs00001\\nACGT\\n" > selected.fna
    printf "gs_id\\toriginal_id\\ngs00001\\tstub\\n" > id_map.tsv
    printf '"${task.process}":\\n    python: stub\\n' > versions.yml
    """
}
