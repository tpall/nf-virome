# nf-virome

Generic Nextflow workflow for viral identification, clustering, quantification, host coupling, lifestyle prediction, and AMG summary from metagenomic assemblies.

## What it does

| Stage | Tool | Output |
| --- | --- | --- |
| **1. IDENTIFY** | geNomad → CheckV → length/quality filter | per-sample filtered viral fasta + per-gene TSV |
| **2. CLUSTER** | skani → greedy centroid ANI clustering (aniclust-equivalent) | `votu_catalog.fa` + cluster table |
| **3. QUANTIFY** | CoverM read mapping | per-sample × vOTU count / TPM matrices + long table |
| **4. HOST_COUPLE** | minced → blast vs vOTUs | exact CRISPR-spacer host links |
| **4b. HOST_IPHOP** | iPHoP (CRISPR + blast + k-mer/codon RF) | calibrated host genus/genome calls |
| **5. LIFESTYLE** | PhaTYP (PhaBOX2) | per-vOTU temperate/virulent call |
| **6. SUMMARIZE** | join external DRAM-v AMG tables | vOTU / sample AMG summaries |
| **PROPHAGE** | geNomad on bins → CheckV trim → 99 % clustering → locus grouping → Pharokka + recombinase HMMs → att core → flank search → excision | `element_catalog.fa`, `element_members.tsv`, `locus_summary.tsv`, `element_machinery.tsv`, `att_core_summary.tsv`, `reference_panel.tsv`, `excision_summary.tsv` |
| **CHARACTERIZE** | geNomad + CheckV on the catalogue → Pharokka (pyrodigal-gv, PHROGs, tRNAscan-SE, ARAGORN, MinCED) → TransTermHP, Infernal/Rfam | per-genome structure table `catalog_traits.tsv` |

Stage 4 runs only if the samplesheet's `bins_dir` column is populated for at least one sample (skip with `--skip_host_couple`). Stage 4b runs only if `--iphop_db` is set. Stage 5 runs only if `--phabox_db` is set. Stage 6 runs only once the external DRAM-v tables exist (see below); it skips gracefully otherwise. Stages 4 and 4b are complementary: HOST_COUPLE gives high-confidence exact-spacer links against the study MAGs, HOST_IPHOP gives broad, calibrated coverage for the majority of vOTUs that carry no matching spacer.

## Prophages in assembled genomes

```bash
nextflow run tpall/nf-virome -profile singularity \
    --bins bins.csv \
    --genomad_db DB --checkv_db DB --pharokka_db DB \
    --bin_taxonomy gtdb_species.tsv \
    --recombinase_hmm recombinase.hmm \
    --outdir results
```

`bins.csv` has two columns, `sample` and `bins_dir`; the run takes the `<sample>_bin<N>` files
each row owns, so a `bins_dir` shared by several cohorts does not widen it. `bins_dir` is an
assembly workflow's refined-bin directory, so this entry point chains straight onto one:
[aftekas](https://github.com/tpall/aftekas) writes `results/binrefine/final_bins`, and its
GTDB-Tk summary is the `--bin_taxonomy` table.

This is not Stage 1 with a different input. A prophage is defined by a host and a position,
and three consequences follow.

**Boundaries decide the catalogue, so trimming comes before clustering.** geNomad over-reads
an element's end by up to 6,708 bp; applying CheckV's host/viral regions cuts the mean
absolute edge error from 7,593 bp to 2,272 bp, scored against a measured att core. Two genomes
calling one element with different edges do not reach the alignment fraction a species needs,
so an untrimmed catalogue splits elements for an annotation reason. In the free-virome path
CheckV only filters; here its contamination table is applied to the sequence.

**One locus can still split, and `LOCUS_MERGE` groups it.** Carriers hold different module
combinations at the same position, so identity stays inside a species while alignment fraction
does not. Measured on one such locus: 96–99 % identity at 37 % alignment on the shorter
sequence, which the 85 % species threshold separates into three elements. The cost is
quantitative — reads from a carrier split across the three references, none reaches a
detection threshold, and prevalence reads as 0 or 1 genomes where the locus is in 14. Two
elements join one locus when copies overlap in one genome, or when a pair reaches
`--locus_min_ani` over at least `--locus_min_af` of the shorter sequence within one host
species. Grouping is single-linkage, which is right for a position and wrong for a species,
so `locus_groups.tsv` is an extra grouping to report prevalence over and never replaces the
catalogue. Report a locus's prevalence as `n_samples_union`, not per element.

**The att core is searched in the genomes, not the catalogue.** attL and attR share a short
direct repeat, because the core is where recombination cut and rejoined, and excision leaves one
copy behind in the chromosome. An assay for the empty site therefore has to bracket the core:
primers placed at a called element edge read zero. The core sits in the host sequence flanking
the element, which a trimmed element no longer carries, so `ATT_CORE` reads the genomes the bins
came from. It runs with every `--bins` run and needs no extra input: the genomes are already in
the pipeline. `--att_window` is 1,200 bp because a called start can sit up to 1,002 bp inside the
element, and `--att_chance_floor` is 13 bp because two random windows share 8 to 12 bp; shorter
candidates stay in `att_core_candidates.tsv` flagged rather than dropped, since an element with
only chance-level repeats is a different statement from one nothing was searched for.

**Most elements are not phages, and `tier` says which.** `lysogenic` is an integrase together
with a terminase or a capsid; `likely_lysogenic` is one of those halves; `cryptic` is none of
the five functions — a part of its host's chromosome that cannot excise. Roughly a third of a
gut catalogue falls in the last class, and keeping it in one column with the rest mixes host
genome recovery into a phage measurement. `--recombinase_hmm` widens the two recombinase calls
by a Pfam scan, because PHROGs leaves some unnamed; the union is the right direction for a
presence claim and the conservative one for an absence claim.

**`--flank_search` lets each element pick its own reference panel.** A panel cannot be chosen by
counting: one host species holds thousands of strains — 470,418 *E. coli* assemblies, 10,336 of
them complete — and whether a given strain shares an element's integration site is a property of
that chromosome, not of its species. So the element's flanking host sequence is the query,
searched at NCBI against that species' sequence, and the sequences that carry **both** flanks are
the panel; nothing is downloaded to find that out. The query is cut from outside the att core
where one was found, because element sequence in the query would select carriers only. A
one-sided hit is reported but not selected — the gap between the flanks is what says whether the
element is there. Thresholds apply to the weaker side, and `--max_references_per_element` is
filled by even spacing down the ranked list rather than from its top — not because the closest
matches are likelier carriers (measured, they are not: across 50 references of one element the 36
carriers and the 14 empty sites both ran 99.95–100 %, which follows from the flank being host
sequence) but because the top of a list where almost everything sits at 100 % is a clonal slice
rather than a sample of the species. `n_candidates` carries the denominator, so "5 genomes" cannot be read as "5 exist"
when it was "5 of 300 taken".

One search takes about seven minutes, and an API key does not change that — measured on the same
query, 6 min 56 s with a key and 6 min 56 s without. The key raises how many *requests* NCBI
allows, not how long its BLAST queue takes, so a catalogue-wide search is paced by the BLAST URL
API's own guidance instead: one submission per 10 s, and volumes above ~50 searches run outside
US business hours. For 112 species that is an off-hours job, not a concurrent one, which is why
`--flank_forks` stays at 1 unless you have reason to raise it. Set `NCBI_API_KEY` (or
`NCBI_APIKEY`) anyway: it is correct practice, and it does raise the rate for the E-utilities the
fetch step uses. The key is forwarded into each task through the environment and never as an
argument, so it stays out of `.command.sh` and process listings; it goes to NCBI and nowhere
else. `reference_accessions.txt` is the input to the fetch step, which runs after this one.

![Why an empty-site construct must be anchored on the att core](docs/images/att-core-boundaries.svg)

The caller's edges sit **inside** the att cores, and not by a little. Across the 175 elements
where a core was found, the left core begins a median 444 bp before the called start and the
right core ends a median 362 bp past the called end; the two offsets together are under 50 bp for
none of them and over 1 kb for 45 %, and the figures are floors for the elements whose copy sits
at the edge of the 1,200 bp search window. The element drawn above, `c99_0002` at 74 bp and
381 bp, is one of the closer ones.

Joining the two called flanks therefore puts hundreds of bases of element sequence across the
join a read has to span, and leaves no core at the join at all — the cores are stranded to either
side of it, while an excised chromosome carries host, one core, host. That construct cannot match
anything, and the empty site read zero in every library until the boundaries were taken from the
core instead.

**`--excision_reads` measures whether an element leaves its site.** The genomes say where an
element sits; only reads say whether it has left, and an integrated copy and a free circular copy
give the same depth over the same bases. So each element becomes four contigs — `integrated`,
`empty`, `circular`, `host` — and the counts are of reads spanning a named join, at MAPQ 20 with
aligned sequence on both sides.

The circle is the direct evidence: its join exists in no chromosome, and unlike the empty site it
survives lytic induction, where the cell dies and the empty chromosome is never sequenced. It
carries the att core **once** while the integrated element carries it **twice** — excision
recombines the two copies, the chromosome keeps one and the circle the other — so a circle built
without dropping a copy is a sequence that exists nowhere, and a read spanning the real join
aligns with a core-length deletion instead of counting.

One reference per element by default: against a combined reference the members of a mosaic family
take each other's reads, and one library's 34 circular reads fell to 3 under a split reference.
Every library is mapped against every reference, so shortlist with `--excision_elements` unless
the catalogue is small. A count with no depth inside the element is reported as an artefact and
excluded from the summary, and `excises` needs more than one library, because a single one cannot
be told from cross-mapping.

Clustering identity defaults to 99 %, not the 95 % species boundary: an element is used as a
marker of one integration event in one host lineage, and at 95 % distinct integrations in
related strains merge.

## Characterise an existing phage catalogue

CHARACTERIZE also runs on its own, on any phage FASTA, with no samplesheet or reads:

```bash
nextflow run tpall/nf-virome -r v0.2.0 \
  --catalog phages.fa \
  --genomad_db /path/to/genomad-db --checkv_db /path/to/checkv-db-v1.5 \
  --pharokka_db /path/to/pharokka_db --rfam_db /path/to/rfam \
  --outdir results -profile singularity        # or docker; add slurm on a cluster
```

- Databases: `pharokka_db` from `install_databases.py -o DIR` (Pharokka container); `rfam_db`
  is a directory holding `Rfam.cm` (after `cmpress`) and `Rfam.clanin` from the Rfam FTP
  `CURRENT/` release, plus an optional `VERSION` file recorded in `versions.yml`.
- Pharokka and TransTermHP run only with `--pharokka_db`, the Rfam scan only with `--rfam_db`.
- Only genomes in `--characterize_quality` (CheckV class; default `High-quality,Complete`) are
  annotated, because tRNA, intron and terminator counts on fragments are undercounts and a
  feature at a contig end cannot be trusted. Use `all` for a catalogue of finished genomes.
- With `--samplesheet`, add `--characterize` to run the same stage on the vOTU catalogue.
- Outputs go to `--outdir` itself with `--catalog`, and to `<outdir>/characterize/` after
  `--samplesheet`.

`catalog_traits.tsv` has one row per input sequence:

| Columns | Source |
| --- | --- |
| `length`, `gc` | sequence |
| `genetic_code`, `recoded` (code 4 = TGA→Trp, 15 = TAG→Gln), `topology` (DTR/ITR/provirus), `virus_score`, `genomad_taxonomy` | geNomad |
| `checkv_quality`, `completeness`, `provirus` | CheckV (+ geNomad `|provirus_` names) |
| `selected` | passed `--characterize_quality`; compare architecture traits only within `selected` |
| `n_genes`, `coding_density`, `spacer_bp_median`, `switch_per10kb`, `rbs_frac` | geNomad gene calls |
| `n_trna`, `n_tmrna`, `n_crispr`, `phrog_<category>` | Pharokka |
| `rfam_riboswitch`, `rfam_intron`, `rfam_ribozyme`, `rfam_trna_like`, `rfam_other` | Infernal/Rfam (hits in `catalog_rfam_hits.tsv`) |
| `n_terminators`, `terminators_per_gene` | TransTermHP |

### Testing

```bash
nextflow run tpall/nf-virome -profile test,docker -stub   # wiring check, no databases (CI runs this)
nextflow run tpall/nf-virome -profile test_prophage,docker -stub   # same, --bins entry point
nextflow run tpall/nf-virome -profile test,singularity \
  --genomad_db DB --checkv_db DB --pharokka_db DB --rfam_db DIR \
  -c conf/test_real.config                           # real run on phiX174, T7, lambda (~32 GB for geNomad)
python -m unittest discover -s tests                 # trait and prophage script unit tests
```

## Quick start

Raw invocation:

```bash
nextflow run tpall/nf-virome \
  --samplesheet samples.csv \
  --outdir results \
  --genomad_db /path/to/genomad-db \
  --checkv_db  /path/to/checkv-db-v1.5 \
  -profile singularity,slurm
```

For the eluring cohorts, build the samplesheet from the shared manifest and launch via the wrapper (parks report/trace/timeline alongside the outputs, handles the optional-stage flags):

```bash
# 620-sample aging cohort (8 projects, one shared vOTU catalog).
# Run on the HPC so --check-files can flag single-end samples.
Rscript assets/build_samplesheet.R assets/samplesheet_aging620.csv \
  --samples assets/aging_samples_620.txt --eluring ../eluring --check-files

export GENOMAD_DB=/path/to/genomad-db CHECKV_DB=/path/to/checkv-db-v1.5
tmux new -s virome
bin/run_pipeline.sh assets/samplesheet_aging620.csv results_aging620
```

The 620-sample id list (`assets/aging_samples_620.txt`) is the aging-cohort membership from `shared/output/ps_aging.rds` (age ≥ 12), so the virome catalog is built over exactly the samples in the bacterial paper.

Sample sheet schema (CSV header required):

| Column | Required? | Notes |
| --- | --- | --- |
| `sample` | yes | unique id, used as the per-sample namespace |
| `contigs` | yes | path to the assembled contigs (`.fa`/`.fa.gz`/etc.) |
| `reads_1` | yes | forward reads (or single-end reads if `single_end=true`) |
| `reads_2` | conditional | reverse reads, required when `single_end=false`, ignored otherwise |
| `bins_dir` | optional | directory of bin FASTAs for HOST_COUPLE; leave blank to skip |
| `single_end` | optional | `true`/`false` (default `false`) |
| `project`, `cohort` | optional | provenance only; ignored by the pipeline |

`assets/build_samplesheet.R` emits this schema from `eluring/data/data_paths.csv`; see `assets/samplesheet_example.csv` for a minimal hand-written example.

## Outputs

```
results/
├── identify/
│   ├── identify_stats.tsv               (per-sample CheckV count summary)
│   ├── filtered/<sample>/<sample>_filtered.fna
│   ├── genomad/<sample>/<sample>_summary/
│   └── checkv/<sample>/
├── dramv_input/                         (flat handoff for downstream DRAM-v)
│   ├── fastas/<sample>_filtered.fna
│   └── genomad_genes/<sample>_virus_genes.tsv
├── cluster/
│   ├── all_filtered.fna                 (sample-prefixed concatenation)
│   ├── votu_catalog.fa                  (representative sequences)
│   ├── votu_clusters.tsv                (representative → member)
│   └── votu_reps.txt
├── quantify/
│   ├── per_sample/<sample>_coverage.tsv
│   ├── votu_count_matrix.tsv  votu_tpm_matrix.tsv
│   └── votu_long.tsv
├── host_couple/
│   ├── all_spacers.fa  spacer_to_bin.tsv  bin_spacer_stats.tsv
│   ├── votu_host_links.tsv
│   └── votu_host_summary.tsv
├── host_iphop/                          (Stage 4b, if --iphop_db)
│   ├── iphop_host_genus.csv  iphop_host_genome.csv
│   └── Detailed_output_by_tool.csv
├── lifestyle/
│   └── votu_lifestyle.tsv               (PhaTYP temperate/virulent)
├── dramv/                               (external DRAM-v run, via bin/run_dramv.sh)
│   └── ANNOTATE/collected_trnas.tsv     (per-vOTU tRNA counts; free genome feature)
└── annotate/summary/                    (Stage 6, once DRAM-v has run)
    ├── votu_amg.tsv  votu_amg_genes.tsv
    ├── sample_amg_abundance.tsv  sample_amg_category_tpm.tsv
    └── amg_stats.tsv
```

## Host prediction (Stages 4 + 4b)

Two complementary callers. `HOST_COUPLE` (Stage 4) matches CRISPR spacers mined
from the study MAGs against the catalog: exact and high-confidence, but only for
the minority of vOTUs a spacer covers. `HOST_IPHOP` (Stage 4b) runs iPHoP, which
fuses CRISPR, blast homology, and genome k-mer/codon-usage similarity into a
calibrated genus/genome call with a confidence score, reaching the rest.

To land iPHoP's calls on the cohort's own bacteria instead of generic GTDB
references, augment the stock db with the study MAGs once (reads the refined bins
and per-sample GTDB-Tk summaries from the assembly outputs), then point
`--iphop_db` at the result:

```bash
BASE_DB=~/db/iphop_db OUT_DB=~/db/iphop_db_plus620 \
  bin/build_iphop_db.sh assets/aging_samples_620.txt ../eluring
```

## DRAM-v AMG annotation (Stage 6, two passes)

DRAM-v ([tpall/DRAM](https://github.com/tpall/DRAM) dev) runs SEPARATELY against
the finished catalog; Stage 6 only joins its tables to the quantification. Its
inputs are already published by discovery: the catalog (`cluster/votu_catalog.fa`)
and the per-sample geNomad genes (`dramv_input/genomad_genes/*_virus_genes.tsv`,
which DRAM-v matches to catalog contigs by their sample-prefixed ids). Run it via
the launcher, which uses the validated catalog-mode flags:

```bash
DRAM_CONFIG=~/dram_dbs.config bin/run_dramv.sh results_aging620
```

Then re-run discovery with `DRAMV2_OUTDIR` set; Nextflow `-resume` reuses the
cached work and only fires SUMMARIZE:

```bash
DRAMV2_OUTDIR=results_aging620/dramv bin/run_pipeline.sh \
  assets/samplesheet_aging620.csv results_aging620
```

(Equivalently, pass `--dramv2_outdir`, or point `--dramv2_annotations` /
`--dramv2_summary` at the two tables directly.)

Safe to run despite tpall/DRAM issue #13: the global `-T` prefilter inflates raw
VOG / V-flag counts but leaves the AMG endpoint unchanged (auxiliary_score is
geNomad/VirSorter-derived; a validation run measured 294 → 294 AMG calls). Stage 6
consumes only that AMG endpoint.

## Profiles

- `standard` — local executor, bring your own resources
- `slurm` — HPC SLURM via `conf/slurm.config`; per-process labels `process_low/medium/high/long`; heavy per-sample stages submit as one job array (`--array_size`)
- `singularity` — enables singularity, autoMounts, common cache dir. Add HPC bind paths via `singularity.runOptions` in your environment config
- `docker` — enables docker (laptops, CI)
- `test` — three small phages in `--catalog` mode (see Testing)

Combine: `-profile singularity,slurm`.

## Defaults

| Param | Default | Source |
| --- | --- | --- |
| `--min_length` | 5000 | bp |
| `--keep_quality` | `Medium-quality,High-quality,Complete` | CheckV |
| `--votu_min_ani` | 95.0 | MIUViG |
| `--votu_min_af` | 85.0 | MIUViG (shorter sequence) |
| `--coverm_min_covered_fraction` | 0.70 | Nayfach 2021 / IMG/VR |
| `--coverm_min_read_pid` | 0.95 | Nayfach 2021 / IMG/VR |
| `--iphop_db` | null | iPHoP DB dir; enables Stage 4b HOST_IPHOP |
| `--phabox_db` | null | PhaBOX2 DB dir; enables Stage 5 LIFESTYLE |
| `--dramv2_outdir` | null | external DRAM-v run dir; enables Stage 6 SUMMARIZE |
| `--bins` | null | CSV (`sample`, `bins_dir`); runs PROPHAGE |
| `--element_min_ani` | 99.0 | one integration event, not one species |
| `--element_min_af` | 85.0 | shorter sequence |
| `--locus_min_ani` | 95.0 | identity for one chromosomal locus |
| `--locus_min_af` | 20.0 | alignment fraction for one locus; also skani's `--min-af` here |
| `--element_prefix` | `e99` | element id prefix |
| `--bin_taxonomy` | null | TSV bin → host species; without it host columns are empty |
| `--recombinase_hmm` | null | HMM library widening the integrase/excisionase calls |
| `--att_window` | 1200 | bp each side of a boundary searched for the att core |
| `--att_min_core` | 8 | shortest repeat reported as a candidate |
| `--att_chance_floor` | 13 | repeat length at which a core counts as evidence |
| `--flank_search` | false | search public sequence for each element's integration site |
| `--flank_bp` | 2000 | bp of host sequence taken each side as the query |
| `--min_flank_bp` | 300 | below this a flank selects on too little |
| `--flank_blast_db` | `core_nt` | remote BLAST database |
| `--flank_max_targets` | 500 | hits requested per species search |
| `--flank_min_pident` | 95.0 | minimum identity of a flank alignment |
| `--flank_min_qcov` | 70.0 | minimum per cent of the flank that must align |
| `--max_references_per_element` | 50 | cap, filled across the identity range |
| `--flank_poll_seconds` | 30 | seconds between polls of a submitted search |
| `--flank_forks` | 1 | searches at once; a key does not make one search faster |
| `--excision_reads` | — | samplesheet of reads; enables the excision stage |
| `--excision_elements` | all | shortlist, since every library maps against every reference |
| `--excision_snap_window` | 800 | how far from a called edge to look for an att core copy |
| `--excision_combined` | false | one reference for every element, at the cost of cross-mapping |
| `--characterize` | false | with `--samplesheet`, run CHARACTERIZE on the vOTU catalogue |
| `--characterize_quality` | `High-quality,Complete` | CheckV classes annotated by CHARACTERIZE, or `all` |
| `--pharokka_db` | null | Pharokka DB dir; enables Pharokka + TransTermHP |
| `--rfam_db` | null | dir with cmpress-ed `Rfam.cm` + `Rfam.clanin`; enables the Rfam scan |
| `--rfam_chunk_size` | 400 | genomes per cmscan task |

`nextflow run tpall/nf-virome --help` lists every parameter (from `nextflow_schema.json`).

## Citing

If you use nf-virome, please cite the underlying tools listed in `CITATIONS.md` (and DRAM-v for Stage 6); exact versions are in the `versions.yml` files emitted next to each output.

## Origin

Consolidates [tpall/eluring-virome](https://github.com/tpall/eluring-virome) v0.1.0: the generic discovery core was extracted here, and the cohort-specific AMG summary stage (SUMMARIZE) was folded back in as Stage 6. nf-virome is now the single canonical pipeline; eluring-virome is retired. DRAM-v itself remains external (tpall/DRAM `-r dev --use_dramv`).

## License

MIT (see `LICENSE`).
