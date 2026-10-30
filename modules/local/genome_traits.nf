process GENOME_TRAITS {
    label 'process_low'

    container 'python:3.12'

    publishDir "${params.outdir}/characterize", mode: 'copy'

    input:
    path catalog
    path genomad_summary
    path genomad_genes
    path checkv_quality
    path id_map
    path gff            // [] when Pharokka did not run
    path rfam           // [] when --rfam_db is unset
    path terminators    // [] when Pharokka did not run

    output:
    path "catalog_traits.tsv",    emit: traits
    path "catalog_rfam_hits.tsv", emit: rfam_hits, optional: true
    path "versions.yml",          emit: versions

    script:
    def opt = [gff ? "--pharokka-gff ${gff}" : '', rfam ? "--rfam ${rfam}" : '',
               terminators ? "--transterm ${terminators}" : ''].join(' ')
    """
    genome_traits.py --fasta ${catalog} --genomad-summary ${genomad_summary} \\
        --genomad-genes ${genomad_genes} --checkv ${checkv_quality} --id-map ${id_map} \\
        ${opt} --prefix catalog

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    printf "id\\tlength\\n" > catalog_traits.tsv
    printf '"${task.process}":\\n    python: stub\\n' > versions.yml
    """
}
