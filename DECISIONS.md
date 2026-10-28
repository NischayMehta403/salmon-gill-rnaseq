# Decision log

Each entry records a decision, why it was made, and what it costs. Entries are appended, never
rewritten; a reversed decision gets a new entry that points back to the old one.
Status: **Active**, **Superseded**, or **Revisit**.

---

### D-001 · Keep the project isolated inside the portfolio repository (2026-10-28) · Active
- **Decision:** all project files live in `research/salmon-gill-rnaseq/` on branch
  `claude/ecstatic-keller-90rc1m`. No file outside this folder is modified.
- **Why:** the repository is a pnpm/Replit portfolio website. The pnpm workspace globs
  (`artifacts/*`, `lib/*`, `lib/integrations/*`, `scripts`) do not include `research/`, so the
  website build is unaffected.
- **Cost:** a research project inside a website repository is unusual; moving it into its own
  repository later is recommended (needs the owner's authorisation).

### D-002 · Work within the cloud session's network policy (2026-10-28) · Active
- **Observed (tested 2026-10-28):** HTTPS to NCBI (eutils, www, ftp, trace, locate, api), EBI
  (ENA, BioStudies/ArrayExpress, Europe PMC), Ensembl, UCSC, Crossref, doi.org, CRAN,
  Bioconductor, Zenodo, figshare and SalmoBase was refused by the egress proxy (HTTP 403 on
  CONNECT). The sanctioned web-fetch tool could not resolve www.ebi.ac.uk either.
  Reachable: conda-forge/bioconda, PyPI, and public AWS S3 open-data buckets, including NCBI's
  `sra-pub-run-odp` (SRA reads), `sra-pub-metadata-us-east-1` (SRA metadata),
  `ncbi-blast-databases` and `pmc-oa-opendata` (PubMed Central open-access articles).
- **Decision:** use NCBI's own open-data buckets as primary sources, and do not route around
  the policy. Blocked hosts are listed in `docs/data_access_and_provenance.md` so the owner can
  allow them.
- **Cost:** GEO series pages, ArrayExpress SDRF files and ENA records could not be read
  directly. Every record is labelled with the evidence actually checked (see D-006).

### D-003 · Discover datasets systematically from the full SRA metadata snapshot (2026-10-28) · Active
- **Decision:** rather than relying only on the four seed accessions, scan every run in NCBI's
  SRA metadata snapshot dated 2026-10-27 (44,994,852 runs) for `organism == "Salmo salar"`
  (28,299 runs). Then filter to RNA-seq runs whose sample attributes mention gill tissue.
- **Why:** this is reproducible, comprehensive, and comes from the repository itself rather
  than from search-engine recall.
- **Cost:** submitters can annotate tissue inconsistently, so gill runs whose tissue is missing or
  misspelled could be missed. The matching rule is broad (`gill|branch`, any attribute) and every
  match is reviewed by hand.

### D-004 · Reference: NCBI RefSeq *Salmo salar* transcripts, quantified with Salmon (2026-10-28) · Active
- **Decision:** extract all taxid-8030 sequences from the `refseq_rna` BLAST database
  (snapshot `2026-10-22-01-05-01`) with HTTP range requests (`sgr.blastdb`). The decoder was
  validated byte-for-byte against NCBI `blastdbcmd`: 300/300 synthetic records and
  77,582/77,582 records of a real NCBI database (11,441 with IUPAC ambiguity codes).
  Quantify reads with Salmon selective alignment. Aggregate to genes from the RefSeq gene
  symbol or LOC identifier given in each record title.
- **Why:** the genome and annotation FTP sites were unreachable. These transcripts are the
  current NCBI RefSeq annotation, which the seed studies' reference (Ssal_v3.1, GCA_905237065.2)
  also uses.
- **Cost:** no genome decoys, and no mitochondrial-genome transcripts, because refseq_rna
  holds RNAs only. Mapping rates will therefore be lower than with a genome-aware index, and
  the resulting counts are not identical to the original authors' STAR/RSEM numbers.
  In an unrestricted environment, use the GCF_905237065.1 RefSeq FASTA and GTF from NCBI FTP
  together with a decoy-aware index. `config/config.yaml` documents both routes.

### D-005 · Toolchain pinning (2026-10-28) · Active
- **Decision:** four micromamba environments (`envs/*.yml` plus explicit lockfiles):
  `sgr-py` (Python 3.12), `sgr-bio` (CLI tools, Snakemake 9.27), `sgr-r` (R 4.5.3 /
  Bioconductor 3.22: DESeq2 1.50.2, tximport 1.38.2, apeglm 1.32.0, fgsea 1.36.2,
  limma 3.68.5, edgeR 4.10.7) and `sgr-gs` (R 4.4 + msigdbr 7.5.1, used only to export
  MSigDB v7.5.1 gene sets).
- **Why:** under R 4.4 / Bioconductor 3.20, GenomeInfoDbData downloads its data from
  bioconductor.org during installation; that download is blocked here. Bioconductor 3.22 no
  longer needs it. msigdbr 7.5.1 bundles its gene sets but has no R 4.5 build.

### D-006 · Verification evidence levels (2026-10-28) · Active
Every catalogue record carries `verification_level`:
- `V3`: the accession and design were confirmed in a **primary repository record** (SRA
  metadata snapshot) **and** in the full text of the associated publication (read from PMC
  open access), where the paper states the accession.
- `V2`: confirmed in the SRA metadata snapshot. The publication was identified, but the
  accession could not be confirmed in its full text (not in PMC open access, or the paper does
  not state the accession).
- `V1`: SRA metadata snapshot only. No publication identified.
- `V0`: lead only, not found in any primary record.
GEO/ArrayExpress-specific fields (series design text, SDRF columns) are marked
`not_checked_blocked` until those sites can be accessed.

### D-007 · AI-assistance disclosure (2026-10-28) · Active
This repository was produced by an AI assistant (Claude Code) working autonomously. The ABG
proposal and review (Proposal Summary, Round 1) ask that AI use be disclosed and that AI not
replace primary data verification. Every generated document therefore carries a disclosure
banner, and items that still need human checking are marked **[VERIFY]**.

### D-008 · Read depth and Salmon mode (2026-10-28) · Active
- **Benchmark** (run SRR15110210, GSE179972 d00_F1; 4 cores; `work/bench`, summarised in
  `results/qc/benchmark_salmon_modes.tsv`):
  - At full depth (23.7 M pairs, gzip intermediates), fastp took 529 s and Salmon took 845 s
    (selective alignment with `--gcBias --seqBias`). Mapping was 90.4% and library type IU.
  - On a 2 M-pair subset, against the full-depth gene counts (32,828 genes with at least
    10 reads), log-CPM Pearson r was 0.9713 with bias models, 0.9714 without and 0.9596
    for `--sketch`. Salmon took 191 s, 48 s and 15 s respectively.
- **Decision:** quantify the **first 6 M spots** of each run, using Salmon selective
  alignment **without** bias models and with **uncompressed** temporary FASTQ.
- **Why:** bias models gave no gene-level gain at four times the cost. Selective alignment
  separates salmonid ohnologues better than sketch mode. 6 M pairs keeps the ~150 planned
  samples within about 8 h on 4 cores.
- **Cost:** about 25% of the reads of a typical run are used, so power for low-count genes
  is lower than in the original papers. Taking the first N spots is unbiased with respect to
  transcript identity for FASTQ-submitted runs, but it can carry flowcell-tile effects on
  quality. The depth sensitivity is checked by comparing 6 M with full depth for SRR15110210.
  Runs larger than 5 GB are streamed from S3 (`fastq-dump -X`) instead of being downloaded.

### D-009 · Reference provenance files are committed (2026-10-28) · Active
- **Decision:** commit `data/reference/` (about 9 MB). It holds the gzipped manifest of
  every extracted transcript (accession, length, sequence MD5), the transcript-to-gene table
  and the extraction summaries. The 405 MB FASTA and the Salmon index stay uncommitted
  (`.gitignore`).
- **Why:** NCBI keeps only recent BLAST database snapshots, so the pinned snapshot
  `2026-10-22-01-05-01` will disappear. The manifest is then the only record of exactly
  which sequences were quantified. The transcript-to-gene table is needed to rebuild gene
  counts from Salmon output without re-extracting the reference.

### D-010 · Add a Norwegian dataset: E-MTAB-8276, SP->LL arm (2026-10-28) · Active
- **Decision:** reprocess the 35 samples of the short-day-then-continuous-light (SP->LL) arm
  of E-MTAB-8276 / PRJEB34224 (Iversen et al. 2020, 2021; Tromsø, Norway; V3). Those are
  ENA time points 68, 89 and 110, fresh water vs a 24 h seawater challenge, 5-6 fish per cell.
  The continuous-light (LL, 72 samples) and short-day (SP, 60 samples) arms are listed in
  `data/curated/sample_sheets/E-MTAB-8276.excluded.tsv`.
- **Why:** without it no Norwegian dataset would be reprocessed, though Norway is the largest
  producing region and has the most gill BioProjects (7). The SP->LL arm is the standard
  smolt-inducing regime. Its seawater contrast matches the theme of PRJNA816922 (USA smolts,
  fresh water vs seawater) and has the same single-end 101 bp chemistry, giving the
  synthesis one like-for-like pair across regions.
- **Why only one arm:** at about 1.5 min per single-end sample, the full 167 samples would add
  about 4 h of compute. The photoperiod-history question addressed by the other arms is
  outside this project's scope. The subset was chosen from the design before any data were
  seen. Labels come from the ENA experimental-factor attributes and are cross-checked
  against the library names.

### D-011 · Theme pairs for the cross-region synthesis are fixed in advance (2026-10-28) · Active
- **Decision:** three pairs of contrasts are compared as like-for-like cross-region examples
  (`config/synthesis.yaml`):
  - AGD: Ireland GSE179972 d16 vs d00 against Australia GSE166760 lesion vs naive;
  - gill disease: Scotland E-MTAB-8855 PGD3 vs PGD1 against Chile GSE293344 damaged vs
    healthy;
  - seawater: USA PRJNA816922 SW vs FW (unstressed) against Norway E-MTAB-8276 SW vs FW.

  The pairs were chosen from the study designs before any differential-expression or
  enrichment result was inspected.
- **Why:** with many contrasts, a post-hoc choice of the best-matching pairs would overstate
  agreement. All other contrast pairs are still reported
  (`hallmark_contrast_concordance.tsv`), so the pre-specified pairs can be judged against the
  background of all pairs.
- **Scope:** results are descriptive (Spearman rho of Hallmark NES; sign agreement among
  pathways significant in both). They are not a test of a regional effect, which is not
  estimable (`region_study_aliasing.json`).

### D-012 · Sensitivity analyses (2026-10-28) · Active
Four checks were defined before the results were seen. Each tests one analysis choice:
1. **Depth.** `src/sgr/depth_check.py` compares the pipeline's 6 M-spot quantification of
   SRR15110210 (and the 2 M-pair benchmark subset) with the same run at full depth. It
   reports gene detection at ≥ 10 reads and log-CPM correlation, overall and by expression
   quartile. Output: `results/qc/subsampling_sensitivity/`.
2. **Outlier handling in PRJNA852873.** The authors excluded sample A25. The main analysis
   keeps all 24 samples, because the outlier call was made with a different pipeline. The
   sensitivity analysis repeats it without A25 (`config/sensitivity/PRJNA852873_noA25.yaml`).
3. **Ohnologue collapse.** Hallmark fgsea is repeated with salmon genes collapsed to human
   genes by their mean Wald statistic instead of the largest |stat|
   (`results/enrichment_mean_collapse/`).

4. **Day-specific seawater response in E-MTAB-8276.** Iversen et al. 2021 (PMC8049429) report
   that FW/SW separation in SP->LL fish is strongest on day 68 and weak on days 89 and 110.
   The primary contrast (`SW_vs_FW`, additive over days) is therefore repeated per day
   (`config/sensitivity/E-MTAB-8276_byday.yaml`). Days are days of the experiment: fish were
   returned to LL on day 60 (PMC7141700), so days 68, 89 and 110 are 1, 4 and 8 weeks after
   re-entry (PMC8049429).

All four are run by `workflow/run_sensitivity.sh` plus the depth-check command, and are
reported next to the main results without replacing them.
