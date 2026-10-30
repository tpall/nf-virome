process GENOMAD_SUMMARY {
    tag "$meta.id"
    label 'process_low'

    container 'quay.io/biocontainers/seqkit:2.8.2--h9ee0642_0'   // any image with gzip

    input:
    tuple val(meta), path(virus_fasta), path(virus_summary), path(virus_genes), path(virus_proteins)

    output:
    tuple val(meta), path("${meta.id}_summary/${meta.id}_virus.fna"),          emit: virus_fasta
    tuple val(meta), path("${meta.id}_summary/${meta.id}_virus_summary.tsv"),  emit: virus_summary
    tuple val(meta), path("${meta.id}_summary/${meta.id}_virus_genes.tsv"),    emit: virus_genes
    tuple val(meta), path("${meta.id}_summary/${meta.id}_virus_proteins.faa"), emit: virus_proteins

    script:
    // The nf-core geNomad module names its outputs after the input FILE and gzips the
    // sequences. Downstream readers (eluring scripts, DRAM-v --genomad_genes) expect the
    // per-sample layout <sample>_summary/<sample>_virus_*, uncompressed, so restore it here.
    // A process rather than publishDir: Nextflow publishes the module's whole output folder
    // as one entry, so neither pattern nor saveAs can reach or rename the files inside it.
    def d = "${meta.id}_summary"
    """
    mkdir -p ${d}
    gzip -cdf ${virus_fasta}    > ${d}/${meta.id}_virus.fna
    gzip -cdf ${virus_proteins} > ${d}/${meta.id}_virus_proteins.faa
    cp ${virus_summary} ${d}/${meta.id}_virus_summary.tsv
    cp ${virus_genes}   ${d}/${meta.id}_virus_genes.tsv
    """

    stub:
    def d = "${meta.id}_summary"
    """
    mkdir -p ${d}
    touch ${d}/${meta.id}_virus.fna ${d}/${meta.id}_virus_proteins.faa
    cp ${virus_summary} ${d}/${meta.id}_virus_summary.tsv
    cp ${virus_genes}   ${d}/${meta.id}_virus_genes.tsv
    """
}
