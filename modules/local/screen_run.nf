process SCREEN_RUN {
    tag "${meta.id}"
    label 'process_medium'

    container 'community.wave.seqera.io/library/bwa_htslib_samtools:83b50ff84ead50d0'

    input:
    tuple val(meta), path(reads)
    path refs
    val  target_pairs
    val  ori
    val  ter

    output:
    tuple val(meta), path("${meta.id}.breadth.tsv")    , emit: breadth
    tuple val(meta), path("${meta.id}.breadth_sub.tsv"), emit: breadth_sub
    tuple val(meta), path("${meta.id}.repl.tsv")       , optional: true, emit: replication
    tuple val(meta), path("subsample/*")               , emit: subsample
    path "versions.yml"                                , emit: versions

    script:
    // FETCH AND MEASURE ARE ONE TASK ON PURPOSE. The reads are the expensive part -- the two
    // screened cohorts are 3.8 and 1.1 Tbp -- and nothing is kept but the numbers and a small
    // subsample, so a run's reads must not outlive the task that measures them. Split across two
    // processes they would sit in the fetching task's work directory for the whole run instead,
    // which for a 600-run cohort is terabytes rather than (concurrency x one run).
    //
    // Reads arrive by Nextflow's own staging, so a URL in the sample sheet is fetched for this
    // task and discarded with it. What the hand-run's curl did and this does not is resume a
    // dropped transfer from the byte it stopped at and rotate between https, http and ftp: no
    // single verified container carries curl alongside bwa and samtools. A truncated download
    // therefore costs the whole file again rather than its tail. What survives is the lesson
    // that cost ten tasks: JUDGE THE FILE, NOT THE TRANSFER. A body can arrive without any
    // error and still be half a gzip stream, so each file is tested before it is mapped and the
    // task fails -- and retries -- if it is not whole.
    def bases  = (meta.base_count ?: 0) as long
    def r1     = reads[0]
    def r2     = reads.size() > 1 ? reads[1] : ''
    def oriarg = ori ?: ''
    def terarg = ter ?: ''
    def args   = task.ext.args ?: ''
    """
    for f in ${r1} ${r2}; do
        gzip -t "\$f" || { echo "not a whole gzip stream: \$f"; exit 1; }
    done

    # -F 4 drops unmapped reads before sorting. Everything downstream reads mapped alignments
    # only, while the references are a few megabytes and a stool metagenome puts well under a
    # percent of its reads on them: sorting the other 99 % wrote a bam the size of the input for
    # no one to read, and killed the deepest run in the merge after its reads had arrived intact.
    #
    # bwa's stderr goes to a file and is shown when the mapping fails. Discarding it to keep the
    # per-batch chatter out of the log also discarded the reason that run failed.
    map () {
        local ref=\$1 out=\$2 rr1=\$3 rr2=\$4
        if ! bwa mem ${args} -t ${task.cpus} "\$ref" "\$rr1" \$rr2 2> bwa.err \\
            | samtools view -u -F 4 - \\
            | samtools sort -@ 2 -o "\$out" -; then
            echo "mapping to \$(basename "\$ref") failed:"
            tail -20 bwa.err
            return 1
        fi
        samtools index "\$out"
    }

    # ---- carriage at full depth: the sensitive table -----------------------------------------
    # Every panel element is kept, including the ones this sample does not carry. The reads are
    # gone when this task ends, so a threshold applied here could never be revisited, while a
    # threshold applied on read stays a choice -- and a zero is a measurement, which its absence
    # cannot be told apart from an element the screen never tried.
    map ${refs}/panel.fna panel.bam ${r1} ${r2}
    {
        printf 'run\\telement\\tbreadth_pct\\tmean_depth\\n'
        samtools coverage -q 20 panel.bam \\
            | awk -v OFS='\\t' -v r='${meta.id}' 'NR > 1 { print r, \$1, \$6, \$7 }'
    } > ${meta.id}.breadth.tsv

    # ---- carriage again, from a fixed number of pairs ----------------------------------------
    # Breadth is depth-dependent and cohorts are not comparable in depth: the two screened here
    # differ by more than tenfold at the median. The full-depth table answers whether an infant
    # carries an element at all; only this one may be set beside another cohort.
    #
    # The subsample takes every stride-th pair rather than the first N. A head would be fair only
    # for a file in flowcell order, and a submitter who depleted host reads or sorted by
    # alignment leaves the unidentified and viral reads at the end -- the very reads a phage
    # screen is for. A stride spans the file whatever its order, for one decompression.
    stride=1
    if [ "${bases}" -gt 0 ]; then
        stride=\$(awk -v b=${bases} -v t=${target_pairs} \\
            'BEGIN { s = int(b / 300 / t); print (s < 1 ? 1 : s) }')
    fi
    i=1
    for f in ${r1} ${r2}; do
        zcat "\$f" | awk -v s="\$stride" 'int((NR - 1) / 4) % s == 0' | gzip > sub_\$i.fq.gz
        i=\$((i + 1))
    done
    sub_pairs=\$(( \$(zcat sub_1.fq.gz | wc -l) / 4 ))
    echo "subsample: stride \$stride, \$sub_pairs pairs kept (target ${target_pairs})"

    # The subsample is published while the reads are not. At this depth it is a hundredth of the
    # download, so a later change to the panel or to the measurement can be re-run on it at once
    # instead of fetching the cohort again.
    mkdir -p subsample
    i=1
    for f in ${r1} ${r2}; do
        cp sub_\$i.fq.gz subsample/${meta.id}_\$i.fq.gz
        i=\$((i + 1))
    done
    printf '%s\\t%s\\t%s\\t%s\\n' '${meta.id}' "\$sub_pairs" "\$stride" '${bases}' \\
        > subsample/${meta.id}.info

    map ${refs}/panel.fna panel_sub.bam sub_1.fq.gz \$([ -s sub_2.fq.gz ] && echo sub_2.fq.gz)
    {
        printf 'run\\telement\\tbreadth_pct\\tmean_depth\\tsub_pairs\\tstride\\n'
        samtools coverage -q 20 panel_sub.bam \\
            | awk -v OFS='\\t' -v r='${meta.id}' -v n="\$sub_pairs" -v s="\$stride" \\
                  'NR > 1 { print r, \$1, \$6, \$7, n, s }'
    } > ${meta.id}.breadth_sub.tsv

    # ---- replication: the depth gradient between origin and terminus -------------------------
    # Mapped to the whole chromosome rather than to the two windows alone, so a read belonging
    # elsewhere cannot pile up in one of them. The medians are taken with sort(1), not awk's
    # asort, which is a gawk extension the cluster's mawk does not have.
    if [ -s ${refs}/replicon.fna ] && [ -n "${oriarg}" ] && [ -n "${terarg}" ]; then
        map ${refs}/replicon.fna replicon.bam ${r1} ${r2}
        chrom=\$(cut -f1 ${refs}/replicon.fna.fai | head -1)
        med () {
            samtools depth -a -Q 20 -r "\$chrom:\$1-\$2" replicon.bam | cut -f3 | sort -n \\
                | awk '{ d[NR] = \$1 }
                       END { if (NR == 0) { print 0; exit }
                             print (NR % 2) ? d[(NR+1)/2] : (d[NR/2] + d[NR/2+1]) / 2 }'
        }
        ori_a=\$(echo ${oriarg} | cut -d- -f1)
        ori_b=\$(echo ${oriarg} | cut -d- -f2)
        ter_a=\$(echo ${terarg} | cut -d- -f1)
        ter_b=\$(echo ${terarg} | cut -d- -f2)
        {
            printf 'run\\treplicon_breadth_pct\\treplicon_mean_depth\\tori_depth\\tter_depth\\tori_over_ter\\n'
            cov=\$(samtools coverage -q 20 replicon.bam | awk 'NR == 2 { print \$6"\\t"\$7 }')
            o=\$(med "\$ori_a" "\$ori_b"); t=\$(med "\$ter_a" "\$ter_b")
            awk -v OFS='\\t' -v r='${meta.id}' -v c="\$cov" -v o="\$o" -v t="\$t" \\
                'BEGIN { print r, c, o, t, (t > 0 ? o / t : "NA") }'
        } > ${meta.id}.repl.tsv
    fi

    cat <<-END_VERSIONS > versions.yml
    "\${task.process}":
        bwa: \$(bwa 2>&1 | sed -n 's/^Version: //p')
        samtools: \$(samtools --version | sed -n '1s/^samtools //p')
    END_VERSIONS
    """

    stub:
    """
    printf 'run\\telement\\tbreadth_pct\\tmean_depth\\n' > ${meta.id}.breadth.tsv
    printf '${meta.id}\\te99_0001\\t91.2\\t12.4\\n' >> ${meta.id}.breadth.tsv
    printf 'run\\telement\\tbreadth_pct\\tmean_depth\\tsub_pairs\\tstride\\n' > ${meta.id}.breadth_sub.tsv
    printf '${meta.id}\\te99_0001\\t64.0\\t2.1\\t1000\\t3\\n' >> ${meta.id}.breadth_sub.tsv
    printf 'run\\treplicon_breadth_pct\\treplicon_mean_depth\\tori_depth\\tter_depth\\tori_over_ter\\n' > ${meta.id}.repl.tsv
    printf '${meta.id}\\t88.0\\t9.0\\t14\\t7\\t2.0\\n' >> ${meta.id}.repl.tsv
    mkdir -p subsample
    echo | gzip > subsample/${meta.id}_1.fq.gz
    printf '${meta.id}\\t1000\\t3\\t0\\n' > subsample/${meta.id}.info
    touch versions.yml
    """
}
