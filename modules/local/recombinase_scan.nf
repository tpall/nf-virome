process RECOMBINASE_SCAN {
    label 'process_medium'

    container 'quay.io/biocontainers/pharokka:1.9.1--pyhdfd78af_0'

    publishDir "${params.outdir}/prophage/recombinase", mode: 'copy'

    input:
    path trimmed_fasta
    path recombinase_hmm

    output:
    path "recombinase_domtbl.txt", emit: domtbl
    path "prodigal-gv.faa",        emit: proteins

    script:
    // Genes are called here rather than reused from pharokka, because the nf-core pharokka
    // module does not publish its protein FASTA and a local copy of that module to add one
    // output would then have to be kept in step with upstream. prodigal-gv and hmmsearch both
    // ship in the pharokka container, so the scan is self-contained.
    //
    // --cut_ga uses each family's own curated gathering threshold instead of one e-value for
    // families of very different length and conservation.
    """
    set -euo pipefail
    prodigal-gv -i ${trimmed_fasta} -a prodigal-gv.faa -p meta -q > /dev/null
    hmmsearch --cut_ga --cpu ${task.cpus} \\
        --domtblout recombinase_domtbl.txt \\
        -o recombinase_hmmsearch.txt \\
        ${recombinase_hmm} prodigal-gv.faa
    echo "proteins with a hit: \$(grep -v '^#' recombinase_domtbl.txt | awk '{print \$1}' | sort -u | wc -l)"
    """

    stub:
    """
    printf "# stub\\n" > recombinase_domtbl.txt
    printf ">stub_1\\nM\\n" > prodigal-gv.faa
    """
}
