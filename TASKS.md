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
- [~] Build run- and project-level gill RNA-seq candidate inventory
- [ ] Identify publications for candidate projects (WebSearch + PMC open access)

## 3 · Verification
- [ ] Confirm accession ↔ publication links in PMC full text (evidence level V3/V2/V1)
- [!] GEO series pages, ArrayExpress SDRF, ENA records — blocked by network policy (D-002)

## 4 · Screening
- [ ] Rubric (YAML) and scorer (Python) with unit tests
- [ ] Standardised sample-metadata table
- [ ] Inclusion/exclusion log, shortlist, comparability classes

## 5 · Pipeline
- [~] Extract RefSeq *S. salar* transcriptome from the BLAST database (D-004)
- [ ] tx2gene table; Salmon index
- [ ] Snakemake workflow: S3 download → fastp → Salmon → tximport
- [ ] DESeq2 and fgsea R scripts
- [ ] Synthetic end-to-end test; unit tests

## 6 · Analysis
- [ ] Metadata completeness and confounding summaries and figures
- [ ] Process shortlisted datasets (as far as compute allows)
- [ ] Within-study DE; enrichment; cross-study pathway synthesis

## 7 · Reporting and QA
- [ ] Literature review, screening report, methods & limitations
- [ ] Feasibility manuscript draft
- [ ] README, reproduction guide, compute requirements, handoff
- [ ] QA pass (tests, link/accession checks, large-file check); commit and push
