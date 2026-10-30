process TRANSTERMHP {
    label 'process_low'

    container 'quay.io/biocontainers/transtermhp:2.09--h9948957_2'

    publishDir "${params.outdir}/characterize", mode: 'copy', pattern: '*.tt'

    input:
    path genomes        // selected.fna
    path gff            // Pharokka GFF (CDS calls on the same short ids)

    output:
    path "terminators.tt", emit: terminators
    path "versions.yml",   emit: versions

    script:
    // Rho-independent terminators at TransTermHP's recommended confidence floor (76).
    // .coords: name start end seqid, minus-strand genes written end-first.
    """
    set -euo pipefail
    awk -F'\\t' '\$3 == "CDS" { split(\$9, a, ";"); id = a[1]; sub("ID=", "", id)
        if (\$7 == "+") print id, \$4, \$5, \$1; else print id, \$5, \$4, \$1 }' ${gff} > genes.coords
    transterm -p /usr/local/data/expterm.dat --min-conf=76 ${genomes} genes.coords > terminators.tt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        transtermhp: 2.09
    END_VERSIONS
    """

    stub:
    """
    printf "SEQUENCE gs00001\\n" > terminators.tt
    printf '"${task.process}":\\n    transtermhp: stub\\n' > versions.yml
    """
}
