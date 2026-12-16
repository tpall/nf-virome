process SCREEN_PREPARE_REFS {
    label 'process_medium'

    container 'community.wave.seqera.io/library/bwa_htslib_samtools:83b50ff84ead50d0'

    input:
    path panel
    path replicon

    output:
    path "screen_refs"   , emit: refs
    path "versions.yml"  , emit: versions

    script:
    // One directory holding every reference the screen maps against, indexed once and staged
    // into every run's task. Separate references rather than one concatenated file, because
    // they answer different questions and a single mapping lets them compete: a read from an
    // element is pulled onto a chromosome that carries its relative, and breadth then reads low
    // for exactly the elements the screen is for.
    def rep = replicon.name != 'NO_FILE' ? replicon : ''
    """
    mkdir -p screen_refs
    cp ${panel} screen_refs/panel.fna
    bwa index screen_refs/panel.fna 2> panel_index.err || { cat panel_index.err; exit 1; }
    samtools faidx screen_refs/panel.fna

    if [ -n "${rep}" ]; then
        cp ${rep} screen_refs/replicon.fna
        bwa index screen_refs/replicon.fna 2> replicon_index.err || { cat replicon_index.err; exit 1; }
        samtools faidx screen_refs/replicon.fna
    fi

    cat <<-END_VERSIONS > versions.yml
    "\${task.process}":
        bwa: \$(bwa 2>&1 | sed -n 's/^Version: //p')
        samtools: \$(samtools --version | sed -n '1s/^samtools //p')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p screen_refs
    touch screen_refs/panel.fna screen_refs/panel.fna.fai screen_refs/panel.fna.bwt
    touch versions.yml
    """
}
