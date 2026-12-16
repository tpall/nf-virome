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

A prophage is defined by a host and a position, so this path differs from Stage 1 in four ways.

- **CheckV trims before clustering**, because two genomes calling one element with different
  edges do not reach the alignment fraction a species needs. In the free-virome path CheckV only
  filters.
- **Clustering is at 99 %**, not the 95 % species boundary: an element marks one integration
  event in one host lineage.
- **`LOCUS_MERGE` groups elements that share a position.** Carriers hold different module
  combinations there, so one locus can still split across clusters. Report such a locus as
  `n_samples_union` in `locus_summary.tsv`; the grouping is single-linkage and never replaces
  the catalogue.
- **`tier` separates phages from the rest.** `lysogenic` is an integrase with a terminase or a
  capsid, `likely_lysogenic` one of those halves, `cryptic` none of the five functions.
  `--recombinase_hmm` widens the recombinase calls with a Pfam scan.

`ATT_CORE` runs with every `--bins` run and needs no extra input. It searches the genomes rather
than the trimmed catalogue, because the core sits in the host sequence flanking the element.
Candidates below `--att_chance_floor` (13 bp) stay in `att_core_candidates.tsv` flagged rather
than dropped.

![Why an empty-site construct must be anchored on the att core](docs/images/att-core-boundaries.svg)

**`--flank_search` lets each element pick its own reference panel.** The element's flanking host
sequence is the query, searched at NCBI against that species' sequence, and the sequences
carrying **both** flanks are the panel; nothing is downloaded to find that out, and
`reference_accessions.txt` is the input to the fetch step that follows. One search takes minutes
and NCBI asks for one submission per 10 s, with volumes above ~50 outside US business hours, so
this is an off-hours job and `--flank_forks` stays at 1. Set `NCBI_API_KEY` (or `NCBI_APIKEY`) in
the launching shell: it is read from the environment, never passed as an argument, and it raises
the rate for the fetch step's E-utilities calls.

**`--excision_reads` measures whether an element leaves its site.** Each element becomes four
contigs — `integrated`, `empty`, `circular`, `host` — and the counts are of reads spanning a
named join at MAPQ 20. The circle is the direct evidence: its join exists in no chromosome and,
unlike the empty site, it survives lytic induction. Every library is mapped against every
element's own reference, so shortlist with `--excision_elements` unless the catalogue is small.
A count with no depth inside the element is reported as an artefact and excluded, and `excises`
needs more than one library.
## Screen another cohort for carriage

```bash
nextflow run tpall/nf-virome -profile singularity \
    --screen_runs runs.csv \
    --screen_panel panel.fna \
    --outdir results
```

`runs.csv` has `run`, `fastq_1`, `fastq_2` and `base_count`. The reads may be local paths or
URLs; either is staged into the task that measures them and discarded with it, so a 600-run
cohort costs disk for the runs in flight rather than for the cohort. `base_count` sets the
subsampling stride and may be 0.

Carriage, not induction: breadth survives depths that counting across a junction cannot. Breadth
is measured twice, at full depth and from `--screen_target_pairs` pairs spread across the whole
file, and only the subsampled table may be set beside another cohort, because breadth rises with
depth. `--screen_min_breadth` (50 % by default) is applied when the per-run tables are collected,
so it stays revisable after the reads are gone; the subsample is published for the same reason.
Pass `--screen_replicon` with `--screen_ori` and `--screen_ter` as `start-end` to add the
origin-to-terminus depth gradient of a closed chromosome.

Outputs are in `screen/`: `screen.breadth.tsv`, `screen.breadth_sub.tsv`,
`screen.carriage_summary.tsv`, the per-run tables, and `subsamples/`. The tables are keyed on the
run alone — a cohort's clinical columns stay in its own sheet and are joined on read.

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
