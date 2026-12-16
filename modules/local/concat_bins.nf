process CONCAT_BINS {
    tag "$meta.id"
    label 'process_low'

    container 'quay.io/biocontainers/seqkit:2.8.2--h9ee0642_0'

    input:
    tuple val(meta), path(bins)

    output:
    tuple val(meta), path("${meta.id}_mags.fna.gz"),    emit: fasta
    tuple val(meta), path("${meta.id}_contig_bin.tsv"), emit: contig_to_bin

    script:
    // geNomad runs once per sample over all of that sample's bins rather than once per bin:
    // the database load dominates a single small genome, and per-sample is still one task per
    // sample for Nextflow to schedule.
    //
    // Bin identity has to survive into the contig name, because bins come from per-sample
    // assemblies and assembler contig names (k141_123) repeat across samples. The separator
    // "~" is absent from both bin ids and assembler contig names, so the split back is
    // unambiguous. Every later step parses the name on that assumption.
    """
    set -euo pipefail

    : > ${meta.id}_mags.fna
    printf "contig\\tbin\\n" > ${meta.id}_contig_bin.tsv

    for f in ${bins}; do
        bin=\$(basename "\$f")
        bin="\${bin%.gz}"
        bin="\${bin%.fa}"; bin="\${bin%.fasta}"; bin="\${bin%.fna}"
        seqkit seq "\$f" \\
            | awk -v b="\$bin" -v map=${meta.id}_contig_bin.tsv '
                /^>/ { name = substr(\$1, 2); print name "\\t" b >> map; print ">" b "~" name; next }
                { print }
              ' >> ${meta.id}_mags.fna
    done

    gzip -n ${meta.id}_mags.fna
    echo "contigs: \$(( \$(wc -l < ${meta.id}_contig_bin.tsv) - 1 ))"
    """

    stub:
    """
    printf ">stub_bin1~k141_1\\nACGT\\n" | gzip -n > ${meta.id}_mags.fna.gz
    printf "contig\\tbin\\nk141_1\\tstub_bin1\\n" > ${meta.id}_contig_bin.tsv
    """
}
