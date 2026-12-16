process FLANK_SEARCH {
    tag "$species"
    label 'process_low'

    container 'python:3.12'

    // One species per task. The search runs at NCBI so that nothing is downloaded to find out
    // which strains share a site: the alternative is pulling 10,336 complete Escherichia coli
    // genomes to find the dozens that do. NCBI's usage guidelines ask an automated client
    // to submit one search per 10 s and to run volumes above about 50 searches outside US
    // business hours, so flank_forks defaults to 1. An API key does not shorten a search (6 min
    // 56 s with and without, same query); it raises the request rate, which matters to the
    // fetch step and not here. The key reaches the task through the environment
    // (nextflow.config), never as an argument.
    maxForks params.flank_forks
    // A search that cannot be made to finish must not take the run down with it: the species
    // that did finish are still a panel, and the ones that did not are visible as missing.
    errorStrategy { task.attempt <= 2 ? 'retry' : 'ignore' }
    maxRetries 2

    publishDir "${params.outdir}/prophage/flank_hits", mode: 'copy'

    input:
    tuple val(species), path(flanks)
    val   blast_db
    val   max_target_seqs
    val   poll_seconds

    output:
    tuple val(species), path("*.tsv"), emit: hits

    script:
    def name = species.replaceAll(/[^A-Za-z0-9._-]+/, '_')
    // The Entrez query scopes the search to this species and to nothing else. An earlier
    // version added "complete genome"[Assembly Level], which is an Assembly-database field and
    // not a nucleotide one: it matched nothing, so every search returned no hits while
    // reporting success. Completeness is not filtered here at all -- SELECT_REFERENCES requires
    // both flanks on one subject sequence, which is the operative test, since a sequence
    // carrying both flanks and the gap between them can show the site whatever its assembly
    // level, and one that does not cannot.
    """
    set -euo pipefail
    flank_search.py \\
        --query ${flanks} \\
        --out ${name}.tsv \\
        --database ${blast_db} \\
        --entrez-query '"${species}"[Organism]' \\
        --hitlist ${max_target_seqs} \\
        --poll ${poll_seconds}
    """

    stub:
    """
    : > ${species.replaceAll(/[^A-Za-z0-9._-]+/, '_')}.tsv
    """
}
