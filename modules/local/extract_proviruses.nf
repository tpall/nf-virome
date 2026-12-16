process EXTRACT_PROVIRUSES {
    tag "$meta.id"
    label 'process_low'

    container 'quay.io/biocontainers/seqkit:2.8.2--h9ee0642_0'

    input:
    tuple val(meta), path(virus_fasta)

    output:
    tuple val(meta), path("${meta.id}_proviruses.fna"), emit: proviruses
    tuple val(meta), path("${meta.id}_provirus_count.tsv"), emit: count

    script:
    // geNomad's virus FASTA holds both free viral contigs and proviruses; only the second
    // kind is an element in a host genome, and only those carry the |provirus_<start>_<end>
    // suffix that gives the position. A free viral contig in a MAG is either a phage that
    // happened to bin or a mis-binned contig, and neither has an integration site to measure.
    """
    set -euo pipefail
    seqkit grep -nrp '\\|provirus_' ${virus_fasta} > ${meta.id}_proviruses.fna || : > ${meta.id}_proviruses.fna
    n_all=\$(seqkit stats -T ${virus_fasta} | awk 'NR==2{print \$4}')
    n_pro=\$(grep -c '^>' ${meta.id}_proviruses.fna || true)
    printf "sample\\tn_virus\\tn_provirus\\n%s\\t%s\\t%s\\n" "${meta.id}" "\$n_all" "\$n_pro" \\
        > ${meta.id}_provirus_count.tsv
    """

    stub:
    """
    printf ">stub_bin1~k141_1|provirus_1_100\\nACGT\\n" > ${meta.id}_proviruses.fna
    printf "sample\\tn_virus\\tn_provirus\\n${meta.id}\\t1\\t1\\n" > ${meta.id}_provirus_count.tsv
    """
}
