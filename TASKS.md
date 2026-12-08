# Task tracker

Legend: `[x]` done · `[~]` in progress · `[ ]` to do · `[!]` blocked (reason given)

## 1 · Audit and setup
- [x] Audit repository (portfolio website, pnpm workspace; no prior analysis code)
- [x] Import team files from the shared Drive "0 - Log" folder → `data/external/team_drive_logs/`
  (left out of the public repository, D-034)
- [x] Test network access; record reachable and blocked hosts (D-002)
- [x] Build pinned environments (`envs/`, D-005)
- [x] Plan, decision log, task tracker

## 2 · Discovery
- [x] Scan NCBI SRA metadata snapshot 2026-10-27 for *Salmo salar* (28,299 runs)
- [x] Build run- and project-level gill RNA-seq inventory (38 BioProjects, 4,942 runs)
- [x] Identify publications for candidate projects (PMC open access, web search)

## 3 · Verification
- [x] Confirm accession ↔ publication links in PMC full text (V3 6, V2 5, V1 27)
- [x] Verify reference list against PMC metadata (28 of 32 verified; `docs/references_verification.tsv`)
- [!] GEO series pages, ArrayExpress SDRF, ENA records: blocked by network policy (D-002);
      open items are marked [VERIFY]

## 4 · Screening
- [x] Rubric (YAML) and scorer (Python) with unit tests
- [x] Dataset catalogue with standardised fields; inclusion/exclusion log; shortlist; classes
- [x] Screening report (`docs/screening_report.md`) and figures 1–4

## 5 · Pipeline
- [x] Extract RefSeq *S. salar* transcriptome from the BLAST database (D-004)
- [x] tx2gene table; Salmon index; human RefSeq Select proteins; DIAMOND orthology
- [x] Snakemake workflow: S3 download → fastp → Salmon → tximport → DESeq2 → fgsea
- [x] Tissue-identity check (D-013) and library-profile check (D-015)
- [x] Synthetic end-to-end test; unit tests (51 tests + 1 BLAST round-trip test, plus the end-to-end test)
- [x] Depth/mode benchmark (D-008)

## 6 · Analysis
- [x] Quantify 7 datasets, 188 runs (10.2 h on 4 cores); 184 runs analysed
- [x] Within-study DE and enrichment for all 7 datasets (23 contrasts)
- [x] Tissue-identity check: 4 GSE179972 runs have a liver profile and are excluded (D-013)
- [x] Library-profile check: PRJNA816922 is 3'-end and is counted without length offset (D-015)
- [x] Replication checks: Talbot 2021 (4 dpi 5,159 vs 4,838 DEGs); Król 2020 (same order,
      about half the published transcript counts)
- [x] Sensitivity: depth, A25, mean-collapse, by-day (D-012); all-30 GSE179972 (D-013); length
      offset (D-015); S44 (D-016); sex (D-017); paired GSE166760 (D-018); theme-pair variants
- [x] Cross-study synthesis: region/study aliasing (rank 7 = 7, 184 samples); merged PCA
      variance partition; theme pairs ranked among 225 cross-study pairs; seawater marker genes
- [x] Figures 5–10 (reviewed for overlap and legibility)
- [x] Exploratory eighth dataset, PRJNA1116796 (Canada, 48 runs; D-019): SW vs FW on vehicle
      samples (1,856 DEGs; no ionocyte switch); peptide effects within fish (0 DEGs)

## 7 · Reporting and QA
- [x] Literature review; screening report; methods & limitations; compute requirements;
      data access & provenance
- [x] Feasibility report (manuscript-style draft, `docs/feasibility_report.md`)
- [x] README with reproduction guide; HANDOFF.md
- [x] QA pass (tests, large-file check, citations); commit and push
- [x] Completion report (`COMPLETION_REPORT.md`)

## 8 · Open (needs the repository owner or wider network access)
- [x] [VERIFY] items in `HANDOFF.md` §3: resolved in phase 2 (D-027), except those listed
      there
- [ ] Decide whether to report the GSE179972 findings (liver runs, duplicated control) and the
      PRJNA552604 pair to the authors or the repositories (`HANDOFF.md` §4)
- [x] Choose a licence: MIT for the code, CC BY 4.0 for the text, figures and results
- [ ] Decide whether to merge pull request #3 into the default branch

## 9 · Phase 2 (from 2026-11-13; `docs/phase2_report.md`)
- [x] Pre-register the analyses (D-020 to D-026), committed before any result
- [x] Record verification: 33/33 claims, 132/132 labels; authors' matrix; reference release (D-027)
- [x] Ninth dataset PRJNA552604: phenotypes matched, processed, reported (D-022)
- [x] Ss4R ohnologue map, separability, co-response and reproducibility of copy differences (D-024)
- [x] Lesion signature: replication, severity, negative controls (D-026)
- [x] Variance ladder, power, pseudo-replication, tank-unit reanalysis (D-025)
- [x] Genetic provenance and sample identity (D-023): lineage, identity, sensitivity analyses,
      exploratory Fst; outcome in D-028
- [x] Effect of the genotype-flagged duplicates on the differential expression (leave-one-out)
- [x] Figures 11-14
- [x] Unit tests for the phase-2 modules (`tests/test_phase2.py`)
- [x] Phase-2 report §3.3 (genotypes), completion report, handoff, pull-request description

## 10 · Phase 2b (from 2026-11-27; `docs/phase2_report.md` §3.7–3.8)
- [x] Pre-register D-029 (deep genotypes of the PRJNA552604 pair) and D-030 (cell-type
      partitioning of ohnologues), committed before any result
- [x] Rebuild the environments and the reference in a fresh container; reference manifest
      identical to the committed one
- [x] D-030: GSE166686 atlas, clusters, copy profiles, H-C1 to H-C3 (outcome in D-031)
- [x] D-029: five runs at 6 M spots, mixture test with calibrations (outcome in D-031)
- [x] Figures 15 and 16; tests for both modules (`tests/test_phase2b.py`)
- [x] Report sections, decision log, handoff, completion report, pull-request description
- [x] D-032: the second fish in F558G is none of the other 21 sequenced fish (outcome in
      D-033; both in-silico controls passed)
