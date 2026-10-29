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

### D-013 · Four GSE179972 runs with a liver profile are excluded; every dataset gets a tissue-identity check (2026-10-28) · Active
- **Finding.** In the first within-study PCA of GSE179972, PC1 explained 82% of the variance
  and separated four of the six 7 dpi fish (d07_F2-F5; SRR15110223-SRR15110226) from all
  other 26 runs. In these four runs:
  - canonical hepatocyte plasma-protein genes are among the most abundant transcripts:
    serum albumin, apolipoproteins A-I and A-II, the fibrinogen chains, transferrin,
    hemopexin, alpha-2-HS glycoprotein and liver-basic FABP. Together these make up 13-18%
    of transcripts (126,000-176,000 TPM), against 1-217 TPM in the other runs;
  - the gill ionocyte transporter panel (Na+/K+-ATPase alpha-1, Rh glycoproteins, CFTR,
    NKCC1) is at 15-30 TPM, against 1,671-4,555 TPM in the other runs;
  - the duplication rate is 0.19-0.22, against about 0.10.

  These are liver transcriptomes, or overwhelmingly liver material, not gill
  (`results/qc/GSE179972/tissue_identity.tsv`). The same four runs match by exact read count
  the libraries that the paper's Table S1 labels 7 dpi F2-F5. The paper itself reports that
  "four of the six AGD-affected samples at 7 dpi clustered together" on a PC1 explaining 70%
  of the variance. It also reports a 7 dpi pattern with "most genes falling between a log2FC
  of − 2 and + 15" (Talbot et al. 2021, PMC8526816, Results).
- **Decision.**
  1. The four runs are excluded from the main GSE179972 analysis
     (`config/analyses/GSE179972.yaml`). The 7 dpi contrast then rests on two fish and is
     reported as indicative only. The 4, 14 and 16 dpi contrasts are unaffected in design,
     but their dispersion estimates no longer absorb the four liver profiles.
  2. The all-30 analysis is kept as a sensitivity analysis
     (`config/sensitivity/GSE179972_all30.yaml`), because it reproduces the sample
     composition of the paper.
  3. Every analysed dataset gets the same check (`src/sgr/tissue_check.py`,
     `config/tissue_markers.yaml`, Snakemake rule `tissue_identity`). A flag is evidence for
     review. A run leaves an analysis only through a documented `exclude_samples` entry.
- **What is not claimed.** Public data cannot show where the swap or contamination arose:
  sampling, RNA extraction, library preparation or submission. Nor can they show whether the
  published 7 dpi gene lists came from exactly these files. The read-count match and the
  paper's own PCA description make it likely. Raising it with the authors or with GEO is the
  repository owner's decision (HANDOFF.md §4).
- **How the panels were chosen.** The liver signal was first noticed among the genes that
  differ most in these four runs. The panels were then written as textbook liver and gill
  markers (`config/tissue_markers.yaml`), not tuned to these runs. The flag threshold (liver
  panel above 1% of transcripts, or above the gill panel) separates the two groups by about
  three orders of magnitude, so the GSE179972 result does not depend on the exact panel.
  The other datasets are screened with the panel unchanged.

### D-014 · What results are committed (2026-10-28) · Active
- **Decision.**
  - Everything under `results/` is committed except the gene-level TPM matrices
    (`results/de/*/gene_tpm.tsv.gz`, 4-5 MB each). Nothing downstream reads them, and they
    are regenerated from `work/salmon` in minutes.
  - Per-contrast DE tables are written with six significant digits
    (`workflow/scripts/deseq2_within_study.R`). This halves their size (1.8 to 0.9 MB for
    30,000 genes). The DEG counts in `de_summary.tsv` are taken before rounding. fgsea reads
    the rounded tables, so enrichment matches the committed DE tables exactly.
  - DE tables are sorted by adjusted p-value with missing values last. Missing values are
    genes removed by DESeq2's independent filtering or Cook's-distance outlier check.
  - Gene count matrices (`gene_counts.tsv.gz`, about 1 MB each) are committed. They are the
    input of the merged PCA.
- **Why.** The DE tables, enrichment tables and counts are the project's main results and
  are needed to check or reuse them without re-quantifying about 2 TB of reads. The TPM
  matrices duplicate the quantification and are not needed for that.
- **Consistency.** GSE179972 was first written before this change, so its DE and
  enrichment are re-run once more before the final commit. A changed R script does not
  trigger re-runs under `--rerun-triggers mtime` (`workflow/run_staged.sh`), so the outputs
  are removed first.

### D-015 · Library profile check; PRJNA816922 is 3'-end and is counted without a length offset (2026-10-28) · Active
- **Finding.** PRJNA816922 runs are single-end, stranded in the sense orientation (Salmon
  `SF`) and about 4 M reads deep. To check the profile, the first 300,000 spots of one run
  per dataset were mapped with `salmon --writeMappings` (`workflow/position_bias.sh`,
  `src/sgr/position_bias.py`; `results/qc/position_bias.tsv`). On transcripts of at least
  2 kb:
  - PRJNA816922: 60% of read starts fall in the last 500 nt, and the median relative start
    is 0.88. This is a 3'-end (tag) profile;
  - the other six datasets have 9-20% of starts in the last 500 nt and a median relative
    start of 0.28-0.63. These are full-length libraries.

  The same check records strandedness. E-MTAB-8276, E-MTAB-8855 and GSE166760 are stranded
  with read 1 antisense (98% reverse), PRJNA1244153 is mostly so (92%), and GSE179972 and
  PRJNA852873 are unstranded (about 50%).
- **Decision.** For 3'-end libraries, read counts do not scale with transcript length.
  Following the tximport guidance for 3'-tagged data, PRJNA816922 is analysed from Salmon's
  gene-summed counts without the average-transcript-length offset (`length_offset: false`
  in its spec; `DESeqDataSetFromMatrix`). All other datasets keep the offset.
- **Effect.** Compared with the offset version, the DEG sets overlap with a Jaccard index of
  0.96-0.98. log2 fold changes correlate at r ≥ 0.998 and Hallmark NES at Spearman
  rho ≥ 0.996, with the same number of significant pathways (±1). The choice does not
  change any conclusion, but the no-offset version is the correct model.
- **Not changed.** Salmon was run with its default effective-length correction for every
  dataset. For a 3'-end library, `--noLengthCorrection` would be more appropriate. At the
  gene level this affects only reads shared between genes. Re-quantifying PRJNA816922 that
  way is listed as a possible refinement (HANDOFF.md).

### D-016 · E-MTAB-8855: S44 is kept; a sensitivity analysis drops it (2026-10-28) · Active
- **Observation.** In the within-study PCA of E-MTAB-8855, S44 (site C, PGD3) lies far from
  every other sample: PC2 = -48, against -21 to +12 for the other 43. Compared with the other
  site C fish, it has higher hemoglobin, cathelicidin, S100 and angiogenin transcripts, and
  lower dermatopontin and mucin-5B-like transcripts. It also lacks several on/off loci of
  the kind seen in E-MTAB-8276. Its gill marker panel is the lowest of the dataset (775 TPM,
  against a median of 2,632), but it is not flagged by the tissue check (liver panel 4 TPM).
- **Context.** Król et al. 2020 removed "one RNA-seq outlier" from site C (n = 43; site C
  13), without naming it. This project's sheet has 14 site C samples, so exactly one site C
  sample is extra. S44 is the obvious candidate, but the paper does not confirm it [VERIFY].
- **Decision.** As for A25 in PRJNA852873 (D-012), the main analysis keeps all samples. The
  only exclusion rule fixed before the results is the tissue-identity check. A sensitivity
  analysis without S44 (`config/sensitivity/E-MTAB-8855_noS44.yaml`) matches the paper's
  composition and is also used for the replication check. It was defined after the PCA was
  seen, and is reported as such.

### D-017 · PRJNA852873: sex is unbalanced; a sensitivity analysis adjusts for it (2026-10-28) · Active
- **Observation.** By the SRA sex field, all six RAS controls are male. Each of the other three
  groups has three males and three females. Sex explains 39% of the variance of PC3 in the
  within-study PCA. Contrasts with RAS_control as the reference therefore mix group with sex.
  These are poly I:C in RAS fish, and the rearing contrast between loch and RAS controls.
- **Decision.** The main analysis keeps the authors' design (`~ tank + group`). A sensitivity
  analysis adds sex (`~ tank + sex + group`, `config/sensitivity/PRJNA852873_sex.yaml`). Sex is
  estimable because three groups contain both sexes. The analysis was defined after the PCA
  was seen and is reported as such.
- **A25.** In the PCA, A25 (RAS poly I:C) lies between the controls and the other stimulated
  fish (PC1 = -12.7, against -40 to -17 for controls and +20 to +46 for stimulated fish). This
  is consistent with the authors excluding it as an outlier. The pre-specified analysis
  without A25 (D-012) is run as planned.

### D-018 · GSE166760: lesion vs distal is also tested paired within fish (2026-10-28) · Active
- **Observation.** Fish F5, F6 and F8 gave both a lesion and a distal biopsy. The main model
  (`~ group`) treats lesion and distal libraries as independent, as stated in the spec.
- **Decision.** A sensitivity analysis compares lesion with distal tissue within fish
  (`~ fish + group` on the six paired libraries; `config/sensitivity/GSE166760_paired.yaml`).
  It was defined after the main results were seen.
- **Result.** 1,024 DEGs, against 2,117 in the unpaired model. With three fish the paired
  model has two residual degrees of freedom. 811 of the 1,024 are also significant unpaired.
  log2 fold changes correlate at r = 0.94, and Hallmark NES at Spearman rho = 0.90. The
  pathway picture does not depend on the pairing.

### D-019 · Add PRJNA1116796 (Canada) as an exploratory eighth dataset (2026-10-29) · Active
- **Decision.** PRJNA1116796 is reprocessed with the same pipeline. It was chosen from the
  eligible datasets in `docs/compute_requirements.md` §6, after the seven-dataset results were
  complete, because it:
  - adds a region (Canada; LaHave River stock; BioSample geo_loc_name "Canada: Guelph");
  - adds a third freshwater/seawater contrast;
  - has its design labels in the BioSample attributes;
  - costs about 2 h of compute.
- **Design.** Eight freshwater and eight seawater juveniles. Each fish gave three gill
  samples, treated ex vivo with vehicle, urocortin-3 or CRF-a.
  - The main analysis compares seawater with freshwater fish on the vehicle samples (8 vs 8).
  - The peptide effects are a secondary analysis within fish (`~ fish + treatment`), kept
    out of the synthesis.
  - The BioSample collection dates (2023-01-01 to 2023-01-08, one per fish number) look like
    placeholders and are not used as a block.
- **Status of its comparisons.** The three theme pairs were fixed before any result (D-011)
  and are unchanged. Comparisons involving the Canadian dataset are exploratory and are
  reported as such (`theme_pair_variants` in `config/synthesis.yaml`). It does enter the
  aliasing check, the merged PCA and the background of cross-study pairs. The earlier
  seven-dataset numbers in the report are updated where they change.
- **Not added.** PRJNA552604 (Scotland, AGD). All of its fish are infected and its
  resistance labels are only in a supplement, so it offers no infected-vs-naive contrast.
