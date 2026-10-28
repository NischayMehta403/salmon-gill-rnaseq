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
- [x] Synthetic end-to-end test; unit tests (36 unit tests + 1 end-to-end test)
- [x] Depth/mode benchmark (D-008)

## 6 · Analysis
- [~] Quantify 7 datasets, 188 samples (queue in `work/queue_next.sh`; log `work/logs/`)
- [~] Within-study DE and enrichment per dataset
- [ ] Replication checks vs published DEG counts (Król 2020; Talbot 2021)
- [ ] Sensitivity: depth (6 M vs full, SRR15110210); PRJNA852873 without A25; mean-collapse
- [ ] Cross-study pathway synthesis; region/study aliasing; merged PCA variance partition

## 7 · Reporting and QA
- [x] Literature review; screening report; methods & limitations; compute requirements;
      data access & provenance
- [ ] Feasibility report (manuscript-style)
- [ ] README with reproduction guide; HANDOFF.md
- [ ] QA pass (tests, large-file check, citations); commit and push
