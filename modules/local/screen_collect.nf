process SCREEN_COLLECT {
    label 'process_low'

    container 'python:3.12'

    input:
    path breadth
    path breadth_sub
    path replication
    val  min_breadth

    output:
    path "screen.breadth.tsv"          , emit: breadth
    path "screen.breadth_sub.tsv"      , emit: breadth_sub
    path "screen.replication.tsv"      , optional: true, emit: replication
    path "screen.carriage_summary.tsv" , emit: summary
    path "versions.yml"                , emit: versions

    script:
    def repl = replication ? "--replication ${replication}" : ''
    """
    screen_collect.py \\
        --breadth ${breadth} \\
        --breadth-sub ${breadth_sub} \\
        ${repl} \\
        --min-breadth ${min_breadth} \\
        --prefix screen

    cat <<-END_VERSIONS > versions.yml
    "\${task.process}":
        python: \$(python3 --version | sed 's/^Python //')
    END_VERSIONS
    """

    stub:
    """
    printf 'run\\telement\\tbreadth_pct\\tmean_depth\\tcarried\\n' > screen.breadth.tsv
    printf 'run\\telement\\tbreadth_pct\\tmean_depth\\tsub_pairs\\tstride\\tcarried\\n' > screen.breadth_sub.tsv
    printf 'run\\tbreadth_carried\\tbreadth_elements_tried\\n' > screen.carriage_summary.tsv
    touch versions.yml
    """
}
