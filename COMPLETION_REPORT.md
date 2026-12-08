# Completion report

> Close-out of the brief *Comparative feasibility analysis of public Atlantic salmon gill
> RNA-seq datasets across aquaculture regions*, phases 1, 2 and 2b. Written on 2026-11-22 and
> updated on 2026-11-27 for the repository owner. AI-assisted (Claude Code; `DECISIONS.md` D-007) and not peer reviewed.
> Every number below comes from a committed file named next to it. This is a summary; the
> details are in the linked files.

**Bottom line.**
- *Phase 1.* The public record cannot support a regional comparison of Atlantic salmon gill
  transcriptomes. Every dataset comes from a single region, so region cannot be separated
  from study.
- *Phase 2.* The records themselves hold up: 33 of 33 claims and 132 of 132 labels were
  confirmed. Genotypes from the reads add a third alias: two of the three regional
  comparisons also cross the two continental lineages of Atlantic salmon. The genotypes
  found sample errors that no record states, and their effect on the results is small.
- *What the data can still show.* Duplicated (Ss4R) genes differ in their responses in ways
  that replicate between studies. A gill-damage programme replicates across diseases and
  regions, but is not lesion-specific. A regional study needs four to six farm sites per
  region, analysed at the site level.
- *Phase 2b.* In a public single-nucleus atlas of the gill, the copies of nearly half of the
  duplicated gene pairs sit in different cell types, and such pairs respond less alike in
  bulk tissue. Deep genotypes show that one Scottish library is mostly another fish's RNA.

The work is on branch `claude/ecstatic-keller-90rc1m`, in pull request #3
(https://github.com/NischayMehta403/Portfolio/pull/3). The pull request is open, and nothing
has been merged into the default branch.

## 1. What was completed

**Phase 1** (2026-10-27 to 2026-10-29; D-001 to D-019)

| Item | Where |
|---|---|
| Inventory of every *S. salar* gill RNA-seq run in the NCBI SRA metadata snapshot of 2026-10-27 (45.0 M runs scanned; 38 BioProjects and 4,942 runs found) | `data/metadata/sra_snapshot/`, `data/curated/inventory/` |
| Literature review | `docs/literature_review.md`, `docs/references_verification.tsv` |
| Screening rubric (6 gates, 11 scored criteria, comparability classes), catalogue, inclusion/exclusion log and shortlist | `config/screening_rubric.yaml`, `data/curated/dataset_catalogue.tsv`, `data/curated/inclusion_exclusion_log.tsv`, `results/tables/shortlist.tsv`, `docs/screening_report.md` |
| Snakemake pipeline with exact environment locks | `workflow/`, `src/sgr/`, `envs/` |
| Reprocessing of 8 datasets (236 runs), with read QC, tissue-identity and library-profile checks | `results/qc/`, `results/tables/dataset_summary.tsv` |
| Within-study differential expression (24 main contrasts), pathway enrichment and a report per dataset | `results/de/`, `results/enrichment/`, `results/reports/` |
| Replication checks against published results, and nine sensitivity analyses | `results/tables/replication_checks.tsv`, `config/sensitivity/` |
| Cross-study synthesis: aliasing check, merged PCA, theme pairs and their robustness | `results/synthesis/` |
| Feasibility report, figures 1–10 | `docs/feasibility_report.md`, `results/figures/` |

**Phase 2** (2026-11-13 to 2026-11-22; D-020 to D-028, fixed in advance in commit `12de167`)

| Item | Where |
|---|---|
| Record verification: 33 claims, 132 labels, 38 BioProjects; the authors' count matrix of GSE179972; the RefSeq release of the reference | `data/metadata/record_verification/`, `data/reference/refseq_release_check.json`, D-027 |
| Ninth dataset, PRJNA552604 (Scotland, AGD severity), with phenotypes from the paper | `config/analyses/PRJNA552604.yaml`, `results/de/PRJNA552604/`, D-022 |
| Genotypes of all 259 runs: lineage, ancestry, mitochondrial clades, sample identity, kinship, exploratory Fst | `results/genotype/`, `workflow/run_genotypes.sh`, D-023, D-028 |
| Effect of the genotype-flagged duplicates on the differential expression (leave-one-out) | `results/genotype/duplicate_de_check*.tsv`, `workflow/run_duplicate_check.sh` |
| Ss4R ohnologue map, separability, co-response and reproducibility of copy differences | `results/ohnologues/`, `workflow/run_ohnologues.sh`, D-024 |
| Lesion signature: replication, severity and negative controls | `results/lesion_signature/`, D-026 |
| Variance components, power of a regional design, pseudo-replication and the tank-unit check | `results/variance/`, D-025 |
| Phase-2 report and figures 11–14 | `docs/phase2_report.md`, `results/figures/fig11-fig14` |
| Updated methods, provenance, compute notes, decision log, tasks, handoff | `docs/`, `DECISIONS.md`, `TASKS.md`, `HANDOFF.md` |
| 91 automated tests (29 for phase 2, 9 for phase 2b) | `tests/` |

**Phase 2b** (2026-11-27 to 2026-12-03; D-029 to D-033, fixed in advance in commits `0905c5a` and `e71fe75`)

| Item | Where |
|---|---|
| Fresh-container rebuild: environments, and the reference from the pinned snapshot (manifest identical to the committed one) | `envs/lock/`, D-031 |
| Cell-type partitioning of Ss4R pairs in the GSE166686 gill atlas (19,610 nuclei) | `results/cell_partition/`, `workflow/run_cell_partition.sh`, D-030 |
| Deep genotypes and a mixture test for the unresolved PRJNA552604 pair | `results/genotype/mixture/`, `workflow/run_mixture_check.sh`, D-029 |
| The other 21 PRJNA552604 fish scored as the second fish in F558G, with two in-silico controls | `results/genotype/mixture/source_scores.tsv`, `workflow/run_mixture_source.sh`, D-032 |
| Report sections 3.7–3.8, figures 15–17, a sixth environment (`sgr-sc`) | `docs/phase2_report.md`, `results/figures/fig15-fig17`, `envs/` |

## 2. Datasets and their suitability

**Screening** (`docs/screening_report.md`). All 38 projects passed the species, gill and
data-availability gates:
- 5 have a within-study location or environment contrast (C1);
- 17 support within-study differential expression only (C2);
- 16 are fit for qualitative use only (C3).

The 22 eligible datasets hold 860 gill BioSamples. Only E-MTAB-8855 contrasts named
locations within one study.

**What "verified" means here.** For the nine reprocessed datasets:
- every run was downloaded from the public SRA bucket and quantified;
- every design label matches its GEO sample record, ArrayExpress SDRF or published table
  (D-027);
- every run was screened for tissue identity and genotyped for lineage and identity (D-028).

| Dataset | Region | Lineage (genotypes) | Runs analysed | Suitability and caveats |
|---|---|---|---|---|
| E-MTAB-8855 | Scotland | European | 44 of 44 | Three named farms; site is bundled with hatchery, date and temperature. Fish nearly unrelated. |
| PRJNA852873 | Scotland (verified in phase 2) | European | 24 of 24 | RAS vs loch rearing with a poly I:C challenge. Tanks nested in rearing origin (D-027). |
| PRJNA552604 | Scotland | European | 23 of 23 | Phase 2 only. Resistant vs susceptible AGD-infected fish. One pair of runs may be one fish or a mixed library (D-028). |
| GSE179972 | Ireland | European | 26 of 30 | AGD time course with day-0 controls only. Four liver-profile runs excluded (D-013); they come from 4 dpi fish. Two controls are one fish (D-028). |
| GSE166760 | Australia (Tasmania) | North American | 11 of 11 | AGD lesion and distal biopsies against naive fish; 3–4 fish per group. |
| PRJNA1244153 | Chile (verified in phase 2) | European | 9 of 9 | Complex gill disease. 34–65% of reads are rRNA. One fish gave a damaged and a non-damaged sample (D-028). |
| PRJNA816922 | USA (Maine) | North American (anchor) | 35 of 35 | Seawater vs fresh water, 24 h test, with or without stress. 3'-end library (D-015). |
| E-MTAB-8276 | Norway | European (anchor) | 35 of 35 | 24 h seawater challenge on three days. The fish are a sibship (D-028). |
| PRJNA1116796 | Canada (Nova Scotia) | North American (anchor) | 16 of 48 (48 in the peptide analysis) | Exploratory (D-019). Gill filaments cultured for 24 h. |

Per-dataset QC values are in `results/tables/dataset_summary.tsv`. Every analysed dataset
passed the read-level QC flags.

## 3. Analyses and environments

**Phase-1 steps** (`docs/methods_and_limitations.md`): first 6 M spots per run, fastp,
Salmon against 96,661 RefSeq transcripts (release GCF_965601325.2-RS_2026_09, D-027),
tximport and DESeq2 with each study's own design, fgsea on MSigDB v7.5.1 through DIAMOND
orthologues, tissue and library checks, replication checks, and a cross-study synthesis with
three theme pairs fixed in advance.

**Phase-2 steps** (`docs/methods_and_limitations.md` §10a; `docs/phase2_report.md` §2):
- record checks against GEO, ArrayExpress, BioProject, PubMed, Dryad and PMC;
- genotypes: bwa-mem2 to one transcript per gene plus the mitochondrial genome, bcftools
  calling on a 36-run panel, KING-robust kinship, PCA, ancestry index, mitochondrial clades;
- ohnologues: DIAMOND and MCScanX with a pike outgroup, read simulation for separability,
  label-swap permutation tests;
- lesion signature: fgsea of salmon gene sets and a module score;
- variance components by the method of moments, limma-type moderation, power by numerical
  integration, both checked by simulation.

**Phase-2b steps:** single-nucleus clustering with scanpy, Harmony and Leiden; cell-type
profiles of Ss4R copies and their split-half reliability; composition-predicted copy
differences; and a binomial mixture model of allele reads for the deep genotypes.

**Environments.** Six conda environments, each with an exact lock file in `envs/lock/`:

| Environment | Main contents |
|---|---|
| `sgr-py` | Python 3.12.16, pandas 3.1.0, pyarrow 25.0.0, matplotlib 3.11.2, pytest 9.1.1 |
| `sgr-bio` | Snakemake 9.27.1, sra-tools 3.4.1, fastp 1.4.0, Salmon 2.8.0, DIAMOND 2.2.8, BLAST 2.17.0 |
| `sgr-r` | R 4.5.3, tximport 1.38.2, DESeq2 1.50.2, apeglm 1.32.0, fgsea 1.36.2 |
| `sgr-gs` | R 4.4.3 and msigdbr 7.5.1, used only to export the MSigDB v7.5.1 gene sets |
| `sgr-geno` | bwa-mem2 2.2.1, samtools 1.22.1, bcftools 1.22, htslib 1.24, MCScanX 1.0.0 |
| `sgr-sc` | Python 3.12, scanpy 1.11.4, anndata 0.12.2, leidenalg 0.10.2, harmonypy 0.0.10, scikit-learn 1.5.2, scipy 1.14.1 |

Everything ran in this session's container (4 vCPU, 15 GB RAM). No paid compute was
provisioned. Phase-2 run times are in `docs/compute_requirements.md` §8; the genotypes took
the longest, at a median of 173 s per run.

## 4. Tests and validation

**Software tests.** On 2026-11-27, in a freshly rebuilt container, `pytest -q` with the tool
paths set (README step 3) gave `90 passed`. The phase-2 and phase-2b tests
(`tests/test_phase2.py`, `tests/test_phase2b.py`) check every new estimator on synthetic
data with a known answer: genotype calls, KING-robust kinship, PCA and ancestry,
dataset-specific identity, Fst, the Ss4R rule, the permutation test, the variance
components, the moderation and the power formulas, the gene mapping, the composition model,
the partial correlation and the mixture model (a clean duplicate, a 20% mixture and a
different fish are told apart).

**Scientific validation.**

| Check | Result |
|---|---|
| GSE179972, 4 dpi vs 0 dpi (Talbot et al. 2021) | 5,159 DEGs, against 4,838 published |
| E-MTAB-8855, site contrasts (Król et al. 2020) | 719, 288 and 117 DEGs, against 1,360, 708 and 240 |
| Runs labelled as one fish (positive controls of the genotypes) | 51 of 51 pairs called the same individual |
| Ohnologue map against known biology | The seven most similar chromosome pairs are the arms of delayed rediploidization (Lien et al. 2016) |
| Variance-component estimator on simulated data | true values recovered, including a nested, rank-deficient design |
| Power formula against simulation (two-fold difference, six fish per site) | simulated vs formula: 0.087 vs 0.087 at 3 sites, 0.805 vs 0.806 at 6, 0.998 vs 0.998 at 10 (`results/variance/simulation_check.tsv`) |
| Reference rebuilt from the pinned BLAST snapshot in a fresh container | all 96,661 accessions and sequence MD5s identical to the committed manifest |
| Mixture test on real calibration pairs (depth ≥ 50) | the known duplicate is "same fish, clean" and two different fish are "different fish", in both directions |

## 5. Findings and limitations

**Phase 1** (`docs/feasibility_report.md`):
1. Region is not estimable: adding region to study leaves the design rank unchanged.
2. Reprocessing reproduces published within-study results.
3. The metadata hid two data problems: four GSE179972 "gill" runs are liver, and
   PRJNA816922 is a 3'-end library.
4. The theme pairs give agreement (gill damage), day-dependent agreement (seawater) and
   strong disagreement (AGD).

**Phase 2** (`docs/phase2_report.md`):
1. **The records hold.** 33 of 33 claims and 132 of 132 labels confirmed. The liver runs are
   liver in the authors' own counts too.
2. **Lineage is a third alias.** The Tasmanian fish are North American; the Chilean, Irish,
   Norwegian and Scottish fish are European. The AGD and seawater theme pairs cross the two
   lineages; the complex gill disease pair does not.
3. **The genotypes audited the samples.** Two GSE179972 controls are one fish, and its four
   liver-profile runs come from four 4 dpi fish. One Chilean fish is in both disease groups.
   The Norwegian fish are a sibship. No fish appears in two studies. Leaving out a copy of
   the duplicate changes the differential expression within the range seen when another
   control is left out, and the fold changes do not move.
4. **A third AGD study sides with Australia**, against Ireland (ρ = 0.89 vs −0.55 to −0.77;
   exploratory). Lineage cannot explain the Irish disagreement.
5. **Duplicate divergence replicates.** 10,288 Ss4R pairs: the copies respond alike (median
   correlation 0.55), and their differences replicate between studies (ρ = 0.35 for the
   seawater pair, the highest of 248).
6. **The damage programme is not lesion-specific.** It replicates in three of three
   predicted contrasts, but also in five of seven negative controls.
7. **A regional study needs sites.** Studies differ 8.5 times more than farms. Four to five
   sites per region give half the genes 80% power for a two-fold difference; three or fewer
   give under 1%. Treating fish as replicates inflates false positives 3- to 34-fold.

**Phase 2b** (`docs/phase2_report.md` §3.7–3.8):
1. **Copies divide the gill's cell types.** In the GSE166686 atlas, 47% of 4,640 expressed
   Ss4R pairs are partitioned among cell types beyond split-half noise, and the more alike
   the copies' cell-type profiles, the more alike their bulk responses (partial ρ = 0.24,
   p = 4 × 10⁻⁵⁵; pre-registered, holds).
2. **The seawater composition test could not be made.** Its positive control failed: 24 h
   of seawater leaves the ionocyte share unchanged (11.6% to 12.0%), and the atlas's own
   seawater response does not resemble the bulk studies.
3. **The unresolved Scottish library is mostly another fish.** F558G carries fish 468's
   genome with about 22% of a second fish's RNA. This is a post hoc reading: the
   pre-registered duplicate calibration failed at depth ≥ 20 and passed at depth ≥ 50.
   The second fish is none of the other 21 sequenced fish (D-032, D-033): every candidate
   fits worse than population rates, while both in-silico controls pass.

**Main limitations** (`docs/methods_and_limitations.md` §10 and limitations 13–18):
- Region is aliased with study everywhere, and with lineage in two theme pairs.
- Few units for the variance components: three farms, six tanks.
- RNA-seq genotypes carry allele-specific expression and paralogue errors; the
  pre-registered site filter kept 246 sites, and the dataset-specific sites were chosen
  after the primary results.
- The ohnologue analysis cannot separate regulatory from cell-type divergence in bulk data;
  the atlas (phase 2b) is of nuclei, from two fish per state, and could not settle it for
  seawater.
- Several analyses were added after their results were seen; each is labelled post hoc.
- The curation was done by an AI assistant and has not been double-checked by a person.

## 6. Outstanding compute and access needs

**Access.** NCBI and EBI hosts were reachable in phase 2. One record remains closed: the
methods of Monette & Velotta 2022 (PRJNA816922 library kit), on `journals.biologists.com`,
which is not on the allowed list. The repository owner can allow that host in the
environment's network settings or read the paper in a browser.

**Compute.** None is needed for the current conclusions. Optional extensions
(`docs/compute_requirements.md` §4–6; *extrapolated*):
- full-depth quantification of the 188 main runs: about 50 h on 4 cores;
- all 22 eligible datasets at the 6 M cap: about 43 h on 4 cores;

## 7. How to reproduce

Run from `research/salmon-gill-rnaseq` on Linux x86-64. The canonical steps are README
§Reproducing (steps 1–8).

1. Create the six environments from the lock files (README steps 1, 7 and 8).
2. Write `work/local_config.yaml` (README step 2) and run the tests (README step 3).
3. Rebuild discovery and screening (README step 4), then run the pipeline for the nine
   datasets (README step 5), the sensitivity analyses and the synthesis (README step 6).
   About 13 h on 4 cores for phase 1, plus 25 min for PRJNA552604.
4. Phase 2 (README step 7): record verification (minutes; needs NCBI and EBI), ohnologues
   (about 15 min), genotypes (about 4–5 h on 4 cores), the duplicate check (about 7 min),
   then the lesion signature, variance ladder, tank-unit check and figures 11–14 (minutes).
5. Phase 2b (README step 8): the cell-type analysis (about 7 min) and the mixture test (about
   45 min on 4 cores, after the reference FASTA of step 5), the second-fish scoring (about
   1 h), then figures 15–17.

A re-run should reproduce the committed results up to floating-point noise, unless the
pinned BLAST snapshot has been retired. In that case, follow `HANDOFF.md` §2.

## 8. Next steps

**For the repository owner** (`HANDOFF.md` §4):
1. Review pull request #3 and decide whether to merge it.
2. Decide whether to report the data-quality findings to the authors or the repositories:
   the GSE179972 liver-profile runs and duplicated control, and the PRJNA552604 library
   F558G, which is mostly fish 468's RNA. Nothing has been sent.
3. ~~Choose a licence.~~ Done: MIT for the code, CC BY 4.0 for the text, figures and results.

**Optional scientific work:**
4. Ask the authors (Robledo et al. 2020) about the library F558G; no public library can
   name the second fish.
5. Re-run the GSE179972 analyses with five controls, if the stricter reading is preferred.
6. Extend the reanalysis to the other eligible datasets (`docs/compute_requirements.md` §6).
7. Separate regulation from composition for the seawater copy differences with a
   single-cell design that samples the same stock before and after transfer, with more
   than two fish per state (the public atlas could not, D-031).
8. Run the regional study that phase 2 sizes: six farm sites per region, six fish per site,
   one genotyped stock, time-matched controls, one protocol, and analysis on site means.
