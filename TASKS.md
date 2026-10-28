# Task tracker

Legend: `[x]` done · `[~]` in progress · `[ ]` to do · `[!]` blocked (reason given)

## 1 · Audit and setup
- [x] Audit repository (portfolio website, pnpm workspace; no prior analysis code)
- [x] Import team files from the shared Drive "0 - Log" folder → `data/external/team_drive_logs/`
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
- [x] Synthetic end-to-end test; unit tests (47 tests + 1 BLAST round-trip test, plus the end-to-end test)
- [x] Depth/mode benchmark (D-008)

## 6 · Analysis
- [~] Quantify 7 datasets, 188 samples (queue in `work/queue_next.sh`; log `work/logs/`).
      Done: GSE179972, PRJNA816922. Running: E-MTAB-8276, then E-MTAB-8855, PRJNA1244153,
      PRJNA852873, GSE166760
- [~] Within-study DE and enrichment per dataset (done for the two finished datasets)
- [x] Tissue-identity check: 4 GSE179972 runs have a liver profile and are excluded (D-013)
- [x] Library-profile check: PRJNA816922 is 3'-end and is counted without length offset (D-015)
- [~] Replication checks: Talbot 2021 4 dpi 5,159 vs 4,838 DEGs; Król 2020 pending
- [~] Sensitivity: depth check done (6 M vs full: log-CPM r 0.991); PRJNA852873 without A25,
      E-MTAB-8276 by day, GSE179972 all 30 runs and mean-collapse run after the queue
      (`workflow/run_sensitivity.sh`)
- [ ] Cross-study pathway synthesis; region/study aliasing; merged PCA variance partition

## 7 · Reporting and QA
- [x] Literature review; screening report; methods & limitations; compute requirements;
      data access & provenance
- [ ] Feasibility report (manuscript-style)
- [x] README with reproduction guide; HANDOFF.md (updated as results arrive)
- [ ] QA pass (tests, large-file check, citations); commit and push
