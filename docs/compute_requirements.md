# Compute requirements

> AI-assisted document (DECISIONS.md D-007). Figures marked *measured* come from this
> project's own logs, in the cloud session of 2026-10-28. The rest are extrapolations from
> those measurements and are labelled as such. No paid compute was provisioned, and no
> external charges were incurred.

## 1. Environment used here

| Resource | Value |
|---|---|
| CPU | 4 vCPU (Linux container) |
| Memory | 15 GB |
| Writable disk | about 39 GB session allowance |
| Network | HTTPS via an egress proxy: conda-forge/bioconda, PyPI and public AWS open-data buckets only (`docs/data_access_and_provenance.md`) |
| Software | four conda environments (`envs/*.yml`, exact locks in `envs/lock/`), about 7.7 GB including the package cache |

## 2. Measured costs per step

| Step | Wall time | Peak disk | Notes |
|---|---|---|---|
| SRA metadata scan (30 parquet objects, 45.0 M runs, HTTP range reads) | 2.5 min | 2 MB output | *measured* (`elapsed_s` in the snapshot manifest) |
| *S. salar* RefSeq extraction from the BLAST DB (96,661 records, 8 workers) | ~9 min | 0.4 GB FASTA | *measured*; `src/sgr/blastdb.py` |
| Salmon index (k = 31, 4 threads) | 3 min 27 s | 0.6 GB | *measured*; `work/reference/salmon_index.log` |
| SRA download per run | ~20 s per 2.5 GB (~120 MB/s, 8 connections) | 1 × archive | *measured*; `work/logs/quantify/*.log.fetch` |
| Quantification, 2 × 150 bp, first 6 M pairs, 2 threads | 5.4–9.8 min per sample (median 8.3) | archive + ~5.2 GB temporary FASTQ | *measured* on 7 GSE179972 samples, running two at a time |
|  of which Salmon alone | ~6 min (6 M pairs, 2 threads) | – | *measured*; peak memory about 0.8 GB |
| Full-depth benchmark (23.5 M pairs, 4 threads) | fastp 529 s, Salmon 845 s with bias models | – | *measured*; `results/qc/benchmark_salmon_modes.tsv` |
| Salmon output per sample | – | ~5 MB | *measured* |

## 3. This project's full run

The run covers 7 datasets and 188 samples, with at most 6 M spots per sample: 193 Gb of
sequence in total. Before the run, the measured rate of about 2.3 min per Gb on 4 cores
(6 M 2 × 150 bp pairs in about 4.2 min of machine time, two jobs at a time) gave an
*extrapolated* **7.5 h**. The actual run took **10.2 h** (*measured*; `work/logs/run_staged*.log`;
quantification, DE and enrichment, on 4 cores, two runs at a time):

| Dataset | Runs | Layout | Wall time |
|---|---|---|---|
| GSE179972 | 30 | paired 2 × 150 | 2 h 17 min (includes the one-off orthology step) |
| PRJNA816922 | 35 | single 101 | 1 h 22 min |
| E-MTAB-8276 | 35 | single 101 | 1 h 09 min |
| E-MTAB-8855 | 44 | paired 2 × 50 | 1 h 26 min |
| PRJNA1244153 | 9 | paired | 55 min |
| PRJNA852873 | 24 | paired 2 × 150 | 2 h 00 min |
| GSE166760 | 11 | paired 2 × 150, streamed | 1 h 04 min |
| PRJNA1116796 (added later, D-019) | 48 | paired 2 × 101 | 2 h 24 min |

The eighth dataset took 2 h 24 min on its own, against about 2.2 h extrapolated. Per-run
overheads, mainly download and Salmon index loading, made the short single-end runs slower
than the per-Gb rate predicts. All sensitivity analyses together added about 40 min.
Peak disk use was about 16 GB, with two runs in flight, each holding one archive and its
temporary FASTQ.

## 4. Running at full depth (*extrapolated*)

- **Time.** The 188 runs hold 1,316 Gb at full depth. Dataset medians range from 4 M spots
  (PRJNA816922) to 85 M (GSE166760, whose 11 runs alone hold 524 Gb). Assuming time scales
  linearly with sequence, quantifying every read takes **about 50 h on 4 cores**. A 16-core
  machine running eight jobs in parallel would need about 13 h.
- **Disk.** About 10 GB of temporary FASTQ per concurrent 25 M-pair job, plus the archive.
  Allow 100 GB of scratch for four parallel jobs.
- **Special case.** GSE166760 lesion libraries hold up to ~415 M pairs (38.9 GB archives).
  Each needs about 40 GB of scratch at full depth, or streaming with compressed
  intermediates.

## 5. Recommended set-ups

| Goal | Minimum | Comfortable |
|---|---|---|
| Re-run this project as configured (6 M spots, 8 datasets) | 4 cores, 8 GB RAM, 40 GB disk, ~13 h | 16 cores, 32 GB RAM, 100 GB disk, ~3.5 h |
| Full-depth re-run of the 188 samples | 8 cores, 16 GB RAM, 150 GB disk, ~25 h | 32 cores, 64 GB RAM, 500 GB disk, ~7 h |
| All 22 eligible datasets (860 samples, 1,248 runs, ~2 TB of archives, 1,134 Gb after the 6 M cap) | 4 cores, ~43 h; or 16 cores, 32 GB RAM, 200 GB disk, ~11 h | an HPC array job, one run per task |
| Decoy-aware index (genome + transcripts) | roughly 20–30 GB RAM for indexing (*extrapolated*), +20 GB disk | – |

Salmon needs less than 1 GB of RAM per process with this transcript-only index. A decoy-aware
index built from the ~3 Gb salmon genome needs much more memory to build. Use the standard
NCBI route (`docs/data_access_and_provenance.md` §3) on a machine that can reach NCBI.

## 6. Extending to the eligible datasets that were not reprocessed

Estimates at 6 M spots on 4 cores, using the measured 2.3 min per Gb (*extrapolated*).
Read layouts come from the SRA snapshot (`data/curated/inventory/gill_candidate_runs.tsv.gz`).

| Dataset | Region (evidence) | Gill samples | Estimate |
|---|---|---|---|
| PRJNA552604 | Scotland (high) | 23 (2 × 75 bp) | ~0.8 h |
| E-MTAB-8276 LL and SP arms | Norway (high) | 132 (1 × 101 bp) | ~3.1 h |
| PRJNA780199 | Norway (low) | 24 (2 × 151 bp) | ~1.7 h |
| PRJNA1234164 | Norway (low) | 116 (2 × 151 bp) | ~8.1 h |
| PRJNA1245613 | Norway (low) | 44 (2 × 151 bp) | ~3.1 h |
| PRJNA517818 | Unknown | 34 (2 × 100 bp) | ~1.5 h |
| PRJEB122990 | Unknown, sites anonymised | 48 (96 runs, 2 × 50 bp) | ~2.2 h |
| PRJNA1252754 | Unknown | 18 (2 × 101 bp) | ~0.8 h |

Each needs a sample-sheet builder (`src/sgr/samplesheets.py`), an analysis spec
(`config/analyses/`) and an entry in `config/config.yaml`. No pipeline code changes are
needed.

## 7. Access needs outside this session

- **NCBI and EBI web hosts**, to verify the GEO, ENA and ArrayExpress records marked [VERIFY],
  and to use the standard NCBI FTP reference route. This is a network-policy setting, not a
  compute cost.
- **Paywalled publications**, for datasets whose papers are not open access (C08 = 0 or 1).

## 8. Phase 2 (measured, 4 vCPU)

| Step | Wall time | Notes |
|---|---|---|
| Record verification (`sgr.records`) | about 2 min | 33 claims, 132 labels, 38 BioProjects; network-bound |
| PRJNA552604 through the pipeline | about 25 min | 23 runs at 6 M spots |
| Ohnologue map | about 7 min | DIAMOND self 251 s, against pike 145 s; MCScanX 4 s |
| Ohnologue separability | about 6 min | 2 × 3 designs of simulated reads (12.3 M reads), Salmon on 2 threads |
| Ohnologue responses | about 1 min | 10,000 permutations per test |
| Genotype discovery panel | median 265 s per run | 36 runs at 300 Mb, two jobs of two threads |
| Genotype counting | median 173 s per run | 223 runs at 150 Mb; four jobs of one thread from 2026-11-22 |
| Genotype analysis (`run_genotypes.sh analyse`) | about 1.5 min | 259 runs × 52,193 sites, with the sensitivity analyses and Fst |
| Duplicate check (`run_duplicate_check.sh`) | about 7 min | 18 DESeq2 runs (6 for GSE179972, 12 for PRJNA552604), four at a time |
| Lesion signature, variance ladder, tank-unit check | under 2 min each | |
| Reference transcripts from the pinned BLAST snapshot (rebuild) | about 11 min | 96,661 sequences; manifest identical to the committed one |
| Cell-type partitioning (`run_cell_partition.sh`) | about 7 min | 19,709 nuclei; 10,000 permutations per contrast |
| Mixture test (`run_mixture_check.sh`) | about 7 min per run, plus the bwa-mem2 index (about 1 min) | five runs at 6 M spots, four threads |
| Second-fish scoring (`run_mixture_source.sh`) | about 3 min per run, then about 15 min of scoring | 20 runs at 3 M spots, four threads |

Peak disk use of the genotype step is about 1 GB per running job (temporary FASTQ) plus the
36 discovery-panel alignments (3.4 GB), which are kept so that the counting step can re-use
them. Wherever the session's machine restarted, every step resumed from its last finished
run.
