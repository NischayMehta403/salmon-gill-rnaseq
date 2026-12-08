# Decision log

Each entry records a decision, why it was made, and what it costs. Entries are appended, never
rewritten; a reversed decision gets a new entry that points back to the old one.
Status: **Active**, **Superseded**, or **Revisit**.

---

### D-001 · Keep the project isolated inside the portfolio repository (2026-10-28) · Superseded by D-034
- **Decision:** all project files live in `research/salmon-gill-rnaseq/` on a dedicated
  branch. No file outside this folder is modified.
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

### D-007 · Verification standard (2026-10-28) · Active
The ABG proposal and review (Proposal Summary, Round 1) require that primary data be verified.
Every claim is therefore traced to a primary record, and items that still need checking
against the original source are marked **[VERIFY]**.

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

---

## Phase 2 (from 2026-11-13)

Phase 1 ended with the completion report of 2026-10-29. On 2026-11-13 the repository owner
asked for the project to be taken further. Entries D-020 to D-026 were written, committed and
pushed **before** any phase-2 result was computed; the commit that adds them is the record.

### D-020 · Phase 2: scope, network access and the pre-registration rule (2026-11-13) · Active
- **Scope.** Five extensions:
  - verification of the dataset records (D-021);
  - a ninth dataset, PRJNA552604 (D-022);
  - genetic provenance and sample identity from the reads (D-023);
  - responses of Ss4R ohnologue pairs (D-024);
  - variance components and the power of a designed regional study (D-025);
  - a cross-study replication test of a gill-lesion signature (D-026).
- **Network.** The owner approved a new cloud environment, "Portfolio", on 2026-11-13. It adds
  `www.ncbi.nlm.nih.gov`, `eutils.ncbi.nlm.nih.gov`, `ftp.ncbi.nlm.nih.gov`, `www.ebi.ac.uk`,
  `ftp.ebi.ac.uk`, `aura.abdn.ac.uk` and `datadryad.org` to the hosts of D-002. D-002's
  "blocked" list therefore no longer holds for NCBI and EBI. Phase-1 results were produced
  without these hosts and are not changed by this.
- **Pre-registration rule.** Each entry states its hypotheses, statistics, thresholds and
  decision rules. Anything decided later is appended to that entry under **Deviations**, with
  the reason. A pilot may be used to fix a technical parameter (run time, coverage), but only
  where the entry says so and never by looking at the outcome being tested.
- **What had been seen when these entries were written.** All phase-1 results: differential
  expression tables, enrichment, synthesis. Not seen: any genotype; any comparison of
  ohnologue pairs; any variance component; any gene-set test of a lesion signature; any
  expression data from PRJNA552604.
- **Status of the claims.** The questions were chosen after phase 1, partly because of its
  results. Fixing the tests in advance removes analytic flexibility. It does not make the
  analyses confirmatory of the original brief. The phase-1 theme pairs (D-011) are unchanged.
- **Housekeeping, not hypothesis tests.**
  - The reference built from the BLAST snapshot (D-004) is compared with the official RefSeq
    transcript file of the same annotation release, by accession and sequence checksum.
  - PRJNA816922 is re-quantified with `--noLengthCorrection` as a sensitivity analysis to
    D-015, if compute allows. The main analysis is not replaced.

### D-021 · Record verification against GEO, ENA, ArrayExpress and PubMed (2026-11-13) · Active
- **What is checked.** Every [VERIFY] item in `HANDOFF.md` §3 and `config/dataset_curation.yaml`,
  the sample labels of the reprocessed datasets, and the four references not yet verified.
- **Sources.** GEO series and sample records; BioProject, BioSample, SRA and PubMed through
  NCBI E-utilities; the ENA portal; BioStudies/ArrayExpress SDRF files; Dryad; the University
  of Aberdeen repository.
- **Evidence.** For each item: the URL, the access date and the quoted field, stored under
  `data/metadata/record_verification/`. Full records are not committed.
- **Evidence level.** A new level `V4` is added to D-006: the GEO or ArrayExpress record
  itself was read, and the sample labels used here were compared with it sample by sample.
- **Rule for conflicts.** If a repository label disagrees with a label used in phase 1, the
  phase-1 analysis is re-run with the corrected labels. Both versions are reported.
- **Rule for scores.** Rubric scores that change (C02, C08, C09) are listed with the old and
  new values. The catalogue and figures 2-4 are regenerated.

### D-022 · Add PRJNA552604 (Scotland, AGD severity) as a ninth dataset (2026-11-13) · Active
- **Supersedes** the "Not added" note in D-019.
- **Why now.** Its per-fish phenotypes are in Additional file 3 of Robledo et al. 2020
  (PMC7106639), and the file's sample IDs equal the SRA sample names (for example `464G`). The
  dataset gives a third AGD study, from a third region, with a severity gradient. That is
  what the lesion-signature test (D-026) needs.
- **Labels.** `condition` (resistant or susceptible), mean gill score, amoebic load (qPCR Ct),
  weight and length, all from Additional file 3. 23 gill samples: 11 resistant and
  12 susceptible. Each fish is from a different full-sib family (paper, Methods).
- **Analysis.** Same pipeline as phase 1. Design `~ condition`; contrast susceptible vs
  resistant, that is, higher against lower gill score and amoebic load.
- **Exclusions.** None in advance. The authors removed outliers after a PCA (their Additional
  file 1) but do not name them, so their exclusions cannot be reproduced. The read-QC and
  tissue-identity flags of phase 1 apply.
- **Known confounder.** Susceptible fish were lighter (409 g against 543 g; paper, Results).
- **Exploratory addition (2026-11-15, after its results were seen).** The Hallmark profile of
  susceptible vs resistant fish is correlated with all 24 phase-1 contrasts
  (`results/synthesis/exploratory_PRJNA552604_hallmark_concordance.tsv`). This is outside the
  role fixed above and is reported as exploratory.
- **Role.** Used in D-023 and D-026 only. It is not added to the D-011 theme pairs, the
  aliasing check, the merged PCA or the background of cross-study pairs, so that the phase-1
  synthesis numbers stay as reported. All of its fish are infected, so it has no
  infected-vs-healthy contrast.

### D-023 · Genetic provenance and sample identity from the RNA-seq reads (2026-11-13) · Active
- **Question.** Region is aliased with study (phase 1). Is it also aliased with the genetic
  lineage of the fish? Atlantic salmon has two deeply diverged lineages, European and North
  American. Farmed stocks are moved between continents, so the rearing country does not give
  the lineage. Genotypes also allow a check that the rubric could not make: whether runs
  labelled as the same fish, or as different fish, really are.
- **Reads.** The first N spots of every run of the nine datasets (259 runs). N is fixed by a
  pilot on four runs that looks at run time and at the number of sites with enough depth,
  not at genotypes.
- **Alignment.** fastp, then bwa-mem2 against one transcript per gene (the longest RefSeq
  transcript of each gene of the phase-1 reference) plus the mitochondrial genome
  NC_001960.1. Only alignments with MAPQ ≥ 30 are used.
- **Target genes.** Genes with a median TPM ≥ 10 in each of the eight phase-1 datasets.
- **Candidate sites.** Found in a discovery panel: the first four runs of each dataset's
  sample sheet (36 runs), called jointly with bcftools. Kept: biallelic SNPs in target genes
  with QUAL ≥ 50 that are at least 5 bp from an indel.
- **Genotypes.** For every run and candidate site, from the reference and alternative read
  counts. Depth ≥ 8 is required. Alternative fraction ≤ 0.10 is homozygous reference,
  0.25-0.75 is heterozygous, ≥ 0.90 is homozygous alternative; anything else is missing.
- **Site filters.** Call rate ≥ 0.8 over all runs and ≥ 0.5 in every dataset. Sites
  heterozygous in more than 70% of all called runs are removed, because fixed heterozygosity
  is the signature of reads from two paralogues.
- **Anchors.** Datasets whose records state the stock:
  - North American: PRJNA816922 (USDA National Cold Water Marine Aquaculture Center, Maine)
    and PRJNA1116796 (LaHave River stock, Nova Scotia);
  - European: E-MTAB-8276 (AquaGen strain, Norway).
- **H-G1, lineage is recoverable.** In a PCA of the genotypes, the North American and the
  European anchors separate completely on one of the first three components. The PCA is
  fitted on at most eight fish per dataset, and the other runs are projected. If no
  component separates the anchors, lineage is reported as not resolvable and H-G2 is not
  assessed.
- **H-G2, predictions for the other datasets.**
  - GSE166760 (Tasmania) is North American: the Tasmanian stock was founded from the River
    Philip, Nova Scotia.
  - GSE179972 (Ireland), E-MTAB-8855 and PRJNA852873 (Scotland) and PRJNA552604 (Landcatch,
    Scotland) are European.
  - PRJNA1244153 (Chile): no prediction. Chilean stocks have Norwegian, Scottish and North
    American origins.
- **Ancestry index.** Diagnostic sites are those where the alternative-allele frequency
  differs by ≥ 0.8 between the European anchor and each North American anchor, in the same
  direction. For every run outside the anchors, the index is the share of North
  American-type alleles at those sites. Below 0.25 is called European-like, above 0.75 North
  American-like, and anything between is reported as intermediate.
- **Mitochondria.** A consensus per run (depth ≥ 20, major allele ≥ 0.9). Pairwise differences
  are clustered. Reported: whether the anchors of the two lineages carry separate clades,
  and where the other datasets fall.
- **H-G3, identity.** Kinship between two runs is the KING-robust estimate at sites called in
  both (at least 200). A pair is "the same individual" at ≥ 0.354 and "first-degree" between
  0.177 and 0.354.
  - PRJNA1116796: the three runs of each of the 16 labelled fish are the same individual, and
    no two runs of different labelled fish are.
  - GSE166760: lesion and distal runs of fish F5, F6 and F8 are the same individual, and no
    other pair is.
  - All other datasets: no two runs are the same individual. Any hit is reported as a possible
    duplicate or label error, and its effect on the differential expression is checked.
  - PRJNA1244153, discovery: are damaged and non-damaged tissue from the same fish? If three
    pairs are found, damaged vs non-damaged tissue is also tested paired within fish, as a
    sensitivity analysis.
  - GSE179972: whether the four liver runs (D-013) match any gill run is reported, with no
    prediction.
- **Use of the result.** Each theme pair is annotated as same-lineage or cross-lineage. No
  effect of lineage on expression is tested, because lineage is aliased with study.
- **Limits stated in advance.** RNA-seq genotypes carry allele-specific expression, RNA
  editing and paralogue errors. The reference is European, so reference bias is expected.
  There are three anchor datasets and no external reference panel.
- **Deviations and parameters fixed later.**
  - *N (2026-11-13, before any genotype was computed).* The pilot used one paired-end run
    (SRR15110210) at 2 M spots, not four runs. It measured 131 s per run for 1 M spots
    (300 Mb) on four threads, and 3.2 Mb of target sequence at depth ≥ 8, against 5.1 Mb at
    2 M spots and 1.7 Mb at 0.5 M. N was then set by sequence, not by spots: the number of
    spots that gives about 300 Mb, that is 1 M spots at 2 × 150 bp and 3 M at 101 bp
    (`results/genotype/run_list.tsv`). Read lengths differ three-fold between datasets, so a
    fixed number of spots would have given them unequal coverage.
  - *Target genes.* 4,275 genes, 9.6 Mb.
  - *Sequence outside the panel (2026-11-15, before any genotype was computed).* The 223 runs
    outside the discovery panel were read to 150 Mb, not 300 Mb, to halve the run time on the
    four available cores; the 36 panel runs kept 300 Mb. One run with no read length or spot
    count in its record (E-MTAB-8855 S8) took the dataset's median read length and was not
    capped.
  - *Mitochondrial clades (2026-11-22, when the code was written, before the analysis
    step).* Runs are compared on core positions: positions with a consensus in at least 90%
    of the runs. A run with a consensus at fewer than 100 positions is set aside before the
    core is defined, and a run with a consensus at fewer than 80% of the core gets no clade.
    Two clades come from average linkage on differences per kb; runs with no difference on
    the core share a haplotype.
  - *Outcome of the site filter (2026-11-22).* 246 of the 52,193 candidate sites passed;
    6,739 were removed as fixed heterozygotes. The rule "call rate ≥ 0.5 in every dataset"
    is set by the dataset with the least gene coverage: PRJNA1244153, whose reads are
    34-65% rRNA, and the four liver-profile runs of GSE179972. With 246 sites, 30 of the 36
    PRJNA1244153 pairs and all 110 pairs that involve a GSE179972 liver-profile run fell
    below 200 shared sites, so two identity questions could not be answered.
  - *Sensitivity analyses (2026-11-22, after the primary results were seen; post hoc).*
    Each question was repeated on the sites informative for it. Identity within a dataset
    uses the sites called in at least 50% of that dataset's runs (1,729-5,289 sites).
    Identity across datasets uses the sites called in at least 50% of the runs of both
    datasets. Lineage uses the sites called in at least 50% of all runs (3,037 sites, 111
    diagnostic). The paralogue filter, the genotype rules and the thresholds are unchanged.
    Both versions are reported, and the pre-registered one is the primary result.
  - *Reading the identity calls (post hoc).* The 51 pairs labelled as one fish are positive
    controls: they give the range of kinship and discordance of true duplicates (0.427-0.475
    and at most 0.034 on the dataset-specific sites). Every unexpected pair is compared with
    that range and with the similarity of the two expression profiles. For the flagged runs,
    three signs of a library that mixes two fish are also reported: heterozygosity, the share
    of allele fractions between the genotype bands, and the median kinship with the other
    runs of the dataset. No threshold was fixed for them, so they are descriptive.
  - *Effect on the differential expression (2026-11-22).* The check that D-023 asks for is
    done by leaving out each fish of the group that holds the duplicated pair in turn
    (`sgr.duplicate_check`). Leaving out a run always lowers power, so the variants that
    leave out one run of the pair are compared with those that leave out another fish.
  - *PRJNA1244153.* One damaged/non-damaged pair from the same fish was found, not three, so
    the paired sensitivity analysis is not run.
  - *Exploratory addition (post hoc).* Hudson's Fst between the fish of each pair of datasets,
    with one run per genetic individual. Runs are joined into one individual when their
    kinship is at least the lowest kinship of the labelled pairs (0.427).

### D-024 · Ss4R ohnologue pairs: co-response and its reproducibility across studies (2026-11-13) · Active
- **Question.** The salmonid whole-genome duplication (Ss4R) left thousands of gene pairs.
  Phase 1 treated them as a nuisance for pathway analysis (D-012). Here they are the object:
  do the two copies respond alike in the gill, and when they do not, is the difference
  reproducible in an independent study?
- **Map.**
  - Source: the RefSeq annotation of Ssal_v3.1 (GCF_905237065.1) from the NCBI FTP site:
    feature table and proteins. One protein per gene, the longest.
  - Homology: DIAMOND blastp, all against all, E ≤ 1e-10.
  - Collinearity: MCScanX with default parameters. A pair is kept if both genes are anchors
    of one collinear block. A gene in several anchor pairs keeps the partner with the highest
    bit score, so pairs are one-to-one.
  - Dating with an outgroup: northern pike (*Esox lucius*) RefSeq proteins. A pair is called
    Ss4R if both copies have the same best pike hit and the two copies are more similar to
    each other than either is to that pike protein.
  - Reported: the number of pairs, the distribution of protein identity, and the pairs of
    chromosomes joined by blocks.
- **Separability.** Reads are simulated from each copy alone, for three designs: single-end
  101 bp, paired-end 2 × 150 bp, and single-end 101 bp from the last 500 nt (3'-end
  libraries). They are quantified with the phase-1 Salmon index. A pair is separable if no
  more than 5% of the reads of either copy are assigned to the other copy's gene in any
  design. The main analyses use separable pairs. All pairs are a sensitivity analysis.
- **Data.** The phase-1 DESeq2 tables of the 24 main contrasts. In a given contrast, a pair
  is used if both copies have a mean normalised count (baseMean) ≥ 20.
- **Positive control.** The copy with the higher expression is the same in different
  datasets: the log ratio of the mean TPM of the two copies correlates between datasets.
- **Q-O1, co-response.** For each pair with both copies usable in at least 12 contrasts, the
  profile correlation is the Pearson correlation of the two copies' Wald statistics across
  the contrasts. Ss4R pairs are compared with random gene pairs matched on the baseMean
  decile of both members (1,000 random sets). Expectation: ohnologues are more correlated.
- **Q-O2, sequence.** Spearman correlation between protein identity and the profile
  correlation. Expectation: positive.
- **Q-O3, reproducible copy-specific responses.** This is the main test.
  - For a pair in a contrast, Δ = log2FC(copy A) - log2FC(copy B), with the unshrunken
    maximum-likelihood estimates. Shrunken estimates are not used: shrinkage is stronger for
    the less expressed copy, which would create a spurious copy difference of the same sign
    in every study.
  - For two contrasts from independent studies, the statistic is the Spearman correlation of
    Δ across pairs. Under the null hypothesis that copy differences are study-specific noise,
    it is zero.
  - The p-value comes from 10,000 permutations that swap the copy labels within pairs in one
    study. The test is two-sided.
  - Primary set: all separable pairs usable in both contrasts. Secondary set, descriptive:
    pairs whose joint response is strong in both studies, |z_A + z_B| / √2 ≥ 3.
  - Contrast pairs: the three theme pairs of D-011. Exploratory: USA vs Canada and Norway vs
    Canada seawater contrasts.
  - Reported with each: the correlation of the pair means between the two studies, so the
    copy-specific part can be compared with the shared part.
- **Replicated divergent pairs.** z_Δ = Δ / √(SE_A² + SE_B²). A pair is listed if |z_Δ| ≥ 2.58
  in both studies with the same sign. The count is compared with the number expected if
  the two studies were independent.
- **Interpretation rule.** Bulk tissue cannot separate two causes of a copy-specific
  response: different regulation within the same cells, or expression of the two copies in
  different cell types whose proportions change. Both are divergence between ohnologues, and
  the text will say that they are not distinguished.
- **Deviations and additions.**
  - *Annotation (before the map was built).* The annotation used is that of fSalSal1
    (GCF_965601325.2), not Ssal_v3.1, because the phase-1 gene set belongs to it (D-027).
  - *"More similar" is measured as percent identity* of the best DIAMOND alignment. The
    number of pairs that also pass with bit scores is reported next to it.
  - *Added after the first results, as context.* The correlation of copy differences is also
    computed for all 248 pairs of contrasts from two different studies, so the theme pairs
    can be ranked against a background, as in phase 1.
  - *Added after the first results, as a robustness check.* The main test is repeated on
    pairs whose copies differ less than two-fold in mean TPM in both datasets, to see whether
    unequal expression of the two copies drives the result.

### D-025 · Variance components and the power of a designed regional study (2026-11-13) · Active
- **Question.** Phase 1 concluded that a regional study needs sites nested in regions. How
  many sites, and how many fish per site?
- **Data.** Gene counts of phase 1. Genes with a mean count ≥ 20 in the dataset.
  Expression is log2 counts per million with a prior count of 0.5, after median-of-ratios
  size factors.
- **Levels of the "variance ladder".**
  - Fish: the residual variance of each dataset under its phase-1 design.
  - Tank: PRJNA852873, three common-garden tanks crossed with four groups.
  - Site: E-MTAB-8855, three farms, adjusted for the PGD score.
  - Study: the variance of the mean expression of each dataset's baseline group across the
    eight phase-1 datasets, for genes tested in all of them. Reported with and without the
    3'-end dataset.
- **Estimator.** Method of moments from the mean squares, per gene. Estimates are not
  truncated at zero for genome-wide means and medians, so those summaries stay unbiased.
- **H-P1.** For the median gene, the between-site variance is at least as large as the
  between-fish variance.
- **Power.** A two-region design with S sites per region and n fish per site. The test is a
  t-test on site means with 2(S - 1) degrees of freedom. Power is computed for differences
  of 1.5-fold, 2-fold and 4-fold at α = 0.001, for S from 2 to 12 and n of 3, 6 and 12, over
  the genome-wide distribution of the two variance components. The formula is checked by
  simulation.
- **H-P2.** With three or fewer sites per region, fewer than half of the genes reach 80%
  power for a 2-fold regional difference, whatever the number of fish per site.
- **Pseudo-replication.** The false-positive rate of a test that treats fish as the unit is
  computed from the same variance components, and checked by simulation.
- **Limits stated in advance.** Three farms and three tanks give two degrees of freedom per
  gene, so single-gene estimates are very noisy; only genome-wide distributions are
  interpreted. The farms of E-MTAB-8855 differ in hatchery, date and temperature, which is
  what "site" means in practice but may not be typical.
- **Deviations.**
  - *Tank level (2026-11-13, before any variance component was computed).* The entry above
    describes the tanks of PRJNA852873 as three tanks crossed with four groups. That came
    from the BioSample labels. The paper states three tanks per freshwater origin (D-027),
    so there are six tanks, nested in rearing origin, each holding stimulated and control
    fish. The tank variance is therefore estimated among the three tanks within each origin,
    adjusted for stimulation (four degrees of freedom instead of two).
  - *Added, post hoc.* The rearing contrast of PRJNA852873 (loch vs RAS) is recomputed with
    tanks as the unit: counts are summed over the two fish of each tank and stimulation
    group, and the three tanks per origin are compared. This is an empirical illustration of
    pseudo-replication, not a pre-registered test.
  - *Shrinkage of per-gene components (2026-11-13, before any variance component was
    computed).* A site or tank mean square has two or four degrees of freedom per gene. For
    the power calculation, which needs a non-negative component for every gene, the site,
    tank and residual mean squares are first moderated towards their genome-wide
    distribution (the scaled inverse chi-square prior of limma's `squeezeVar`), and the
    component is then truncated at zero. The genome-wide means and medians of the ladder use
    the raw, untruncated estimates, as stated above.
  - *Baseline groups for the study level:* PGD 1 (E-MTAB-8855), Control (PRJNA1244153), 0 dpi
    (GSE179972), naive (GSE166760), fresh-water control (PRJNA816922), fresh water
    (E-MTAB-8276), the two control groups (PRJNA852873) and fresh-water vehicle samples
    (PRJNA1116796).

### D-026 · A gill-lesion signature and its replication in other studies (2026-11-13) · Active
- **Question.** Phase 1 found agreement between damaged gills in Scotland and Chile, and
  disagreement between the two AGD datasets. Is there a local lesion programme that
  replicates across diseases, regions and laboratories?
- **Signature.** From GSE166760 (Australia), lesion vs distal tissue of infected fish, in the
  phase-1 main analysis: genes with adjusted p < 0.05 and |shrunken log2 fold change| ≥ 1.
  They form an "up" set and a "down" set. Each is capped at the 500 genes with the largest
  |Wald statistic|.
- **Test.** fgsea of both sets on the genes of each target contrast, ranked by the Wald
  statistic. Replication in a contrast means a positive enrichment score for the up set and
  a negative one for the down set, both with BH-adjusted p < 0.05 over all tested contrasts.
- **Targets and predictions.**
  - Chile, damaged vs non-damaged tissue, and damaged tissue vs healthy fish: replication.
  - PRJNA552604 (Scotland), susceptible vs resistant: replication. Also, across its 23 fish,
    the module score (mean z-score of the up set minus that of the down set) rises with the
    mean gill score and falls with the amoebic-load Ct. Spearman tests, one-sided, α = 0.05.
  - Scotland E-MTAB-8855, PGD 3 vs PGD 1: no prediction. The contrast had no significant
    gene in phase 1.
  - Ireland, 16 dpi vs 0 dpi, and 14, 7 and 4 dpi: no prediction, tested two-sided. Phase 1
    found opposite pathway directions.
- **Negative controls.** The seawater contrasts (USA, Norway, Canada), the poly I:C contrasts
  (PRJNA852873) and the handling-stress contrasts (USA). No replication is expected.
- **Replicated core.** Signature genes that are also significant, with the same sign, in a
  Chilean lesion contrast. The list is reported with RefSeq product names.
- **Limit stated in advance.** The signature and the Chilean targets were chosen after
  phase 1 had shown pathway-level agreement between damaged gills. Only PRJNA552604 is a
  dataset that had not been analysed in any form.
- **Outcome and additions (2026-11-13).**
  - The three predicted replications were observed, and the module score followed severity
    in PRJNA552604 as predicted.
  - **The negative controls failed.** Five of the seven contrasts in which no replication
    was expected also met the criterion (one reversed; one gave no fgsea p-value for the down
    set and is reported as not estimable). So the criterion of this entry does not show that
    the signature is specific to lesions. This is reported as it stands.
  - *Added after the test, as a description of effect size:* for each contrast, the share of
    signature genes with the expected sign, the numbers of signature genes significant with
    the expected and with the opposite sign, and the correlation of Wald statistics with the
    discovery contrast over all genes (`results/lesion_signature/replication.tsv`).

### D-027 · Outcome of the record verification (2026-11-13) · Active
- **Result.** 33 of 33 claims about the records were confirmed
  (`config/record_claims.yaml`, `data/metadata/record_verification/record_claims.tsv`), and
  132 of 132 sample labels are identical to the GEO sample records or the ArrayExpress SDRF
  (`label_checks.tsv`). No label used in phase 1 had to be changed.
- **Corrections to earlier entries.**
  - *D-004, reference.* The phase-1 transcripts are not the annotation of Ssal_v3.1. They are
    RefSeq annotation release GCF_965601325.2-RS_2026_09 on the newer assembly fSalSal1:
    96,336 records are identical, by accession, version and sequence, to the official
    transcript file of that release, against 5,901 for the Ssal_v3.1 release
    (`data/reference/refseq_release_check.json`). The official file has 20,387 more
    accessions. Every one of them has the same sequence as a record in the reference
    (19,011 rRNA, 993 ncRNA, 378 mRNA and 5 others), because the BLAST database stores
    identical sequences once. Consequence: genes with identical transcripts are represented
    by one gene, which also happens in a Salmon index built from the full file.
  - *D-013, liver runs.* The count matrix that the authors of GSE179972 deposited in GEO shows
    the same four samples as liver: 17-25% of their counts are in the liver panel, against
    less than 0.03% in the other 26 samples
    (`data/metadata/record_verification/GSE179972_author_counts_panels.tsv`). The finding
    does not depend on this project's pipeline or on the SRA upload. The GEO sample records
    label all four as gill, 7 dpi.
  - *D-016, S44.* The ArrayExpress record names the library the authors removed: fish 95,
    which is S44. The main analysis still keeps S44, because no check of this project flags
    it. The analysis without S44 is the like-for-like comparison with the paper.
  - *D-011, seawater pair.* The seawater exposure of PRJNA816922 is a 24 h seawater tolerance
    test (Monette & Velotta 2022, abstract), the same duration as in E-MTAB-8276.
  - *D-019, Canada.* The dataset is published (Culbert et al. 2025). Its samples are gill
    filaments cultured for 24 h in one medium. Its seawater contrast therefore compares
    filaments of seawater- and freshwater-acclimated fish after a day in culture.
- **PRJNA852873.**
  - The region is confirmed: fish from a commercial producer in Scotland, held at Machrihanish.
  - There is one RAS site and one loch site, so rearing system is aliased with site.
  - The tanks are nested in rearing origin (three per origin), although the BioSample labels
    14-16 are the same for both origins. Following the conflict rule of D-021, the poly I:C
    response is re-estimated within each origin, with that origin's tanks as blocks
    (`config/sensitivity/PRJNA852873_RAS.yaml`, `PRJNA852873_LOCH.yaml`). The phase-1 results
    stay as reported. The rearing contrast has three tanks per origin as its true
    replication (D-025).
- **Scores that changed** (`data/metadata/record_verification/score_changes.tsv`). No dataset
  changes class.
  - PRJNA852873: C02 0 to 3, C08 1 to 2.
  - GSE293344: C02 2 to 3.
  - PRJNA1116796: C08 0 to 2.
  - PRJNA552604: C03 and C09 1 to 2, after its phenotypes were matched (D-022).
- **Evidence level.** `V4` is given only where `V3` already held. Every label comparison is
  also written to a new catalogue column, `record_check`.
- **Still open.**
  - The library kit of PRJNA816922. The article is on a host that is not on the allowed list
    (`journals.biologists.com`). The 3'-end profile itself is measured (D-015).
  - Five notes on datasets that were not reprocessed (`config/dataset_curation.yaml`).

### D-028 · Outcome of the genotype analysis (2026-11-22) · Active
- **Lineage (H-G1, H-G2).** Both hypotheses hold (`results/genotype/`).
  - PC1 (29% of the genotype variance) separates the anchors completely: North American
    anchors −14.8 to −9.7, European anchor +5.5 to +6.6.
  - GSE166760 (Tasmania) is North American-like (ancestry index 0.85-0.93). The four
    datasets predicted European are European-like (dataset medians 0.11-0.17).
    PRJNA1244153 (Chile, no prediction) is European-like (0.04-0.10).
  - No run is a hybrid. Two European runs score 0.26 on the 23 diagnostic sites, just
    inside the intermediate band; on the 111 sensitivity sites they score 0.15 and 0.17, and
    every European run is at most 0.20 and every North American run at least 0.89.
  - The mitochondrial clade agrees with the nuclear call in all 252 runs that have a clade;
    seven PRJNA1244153 runs cover too little of the mitochondrial core.
  - On the 3,037 sites of the sensitivity analysis the calls are the same, and the two
    ancestry indices correlate at r = 0.996.
- **Identity (H-G3).**
  - The PRJNA1116796 and GSE166760 predictions hold: 48 of 48 and 3 of 3 labelled pairs
    are the same individual, and no other pair of those datasets is.
  - The prediction that no other two runs are the same individual does not hold. The
    pre-registered analysis calls 22 unexpected pairs; the dataset-specific sites call 14
    (`flagged_pairs.tsv`). The 51 labelled pairs, the positive controls, have kinship
    0.427-0.475 and discordance at most 0.034 on those sites. The 14 pairs are read as
    follows.
    - *GSE179972, d00_F4 and d00_F5: one fish.* Kinship 0.463, within the control range.
      The two expression profiles are the most similar of the 325 pairs in the analysis.
    - *GSE179972, the four liver-profile runs: four of the 4 dpi fish.* d07_F2 to d07_F5
      match d04_F1 to d04_F4, in order (kinship 0.436-0.456). This answers the question that
      D-023 left without a prediction. The pre-registered sites could not answer it.
    - *PRJNA1244153: one fish in both disease groups.* The damaged run GSM8880602 and the
      non-damaged run GSM8880604 come from one fish. The other four runs from affected
      fish come from four different fish.
    - *PRJNA552604, F468G and F558G: unresolved.* Kinship 0.394. That is above any
      non-duplicate pair in this project, but below every labelled pair. Their expression
      profiles are the most similar pair of the dataset. F558G also has the highest
      heterozygosity and the highest median kinship with the other fish of its dataset.
      This fits a library that holds RNA from fish 468 mixed with another fish's RNA. It
      also fits a duplicate with a poorer library, and the data cannot tell these apart.
    - *E-MTAB-8276, seven pairs: close relatives, not duplicates.* Every pair has lower
      kinship (0.354-0.375) and higher discordance (0.057-0.067) than any labelled pair, and
      six of the seven span two sampling days or two treatment groups. In all, 584 of the
      595 pairs fall in the first-degree range, with median kinship 0.28: the fish form a
      sibship.
  - The pre-registered analysis also flagged PRJNA852873 A42 and A43 (0.361). On the
    dataset-specific sites that pair is first-degree (0.308).
  - No fish appears in two datasets: no cross-dataset pair is the same individual, in
    either analysis (29,092 pairs). Thirteen pairs reach the first-degree range (at most
    0.22). They involve three runs again and again, so they are not read as relatives.
- **Effect on the differential expression** (`results/genotype/duplicate_de_check_summary.tsv`).
  - *GSE179972.* Leaving out one copy of the duplicated control removes 9-27% of the
    significant genes. Leaving out another control changes the count by −28% to +21%
    (median per contrast −12% to +3%). Leaving out d00_F5 gives the fewest genes in three
    of the four contrasts, the expected sign of a control group that looks more uniform than
    it is. The effect is within what one fish can do, and the fold changes do not move
    (Spearman ρ ≥ 0.987 against the primary analysis).
  - *PRJNA552604.* Leaving out F468G or F558G leaves 5 or 3 significant genes, against 9.
    Leaving out the other susceptible fish leaves 2 to 184. The nine genes of §3.2 are not
    a stable result, and the flagged pair does not drive them.
- **Decisions.**
  - The primary analyses are not changed. The 0 dpi group of GSE179972 holds five fish, not
    six, and its contrasts are slightly optimistic. Any new use of GSE179972 should leave out
    d00_F4 or d00_F5.
  - The four liver-profile runs stay excluded (D-013). They are not extra 7 dpi fish, so the
    7 dpi contrast rests on two fish, as phase 1 assumed.
  - PRJNA1244153: one pair is not enough for the paired analysis (D-023). The
    damaged-vs-non-damaged contrast is partly paired, and the unpaired model is conservative
    for it. The contrasts with the control fish are not affected.
  - Theme pairs (`results/genotype/theme_pairs_lineage.tsv`): the AGD pair (Ireland,
    European; Australia, North American) and the seawater pair (USA, North American; Norway,
    European) cross the two lineages. The complex gill disease pair (Scotland, Chile) does
    not.
  - The GSE179972 and PRJNA552604 findings join the evidence that the owner may send to the
    data curators (`HANDOFF.md`).
- **Correction to D-027.** The open notes in `config/dataset_curation.yaml` are eight, on six
  datasets that were not reprocessed, not five.

---

## Phase 2b (from 2026-11-27)

On 2026-11-27 the repository owner asked for the work to continue. Two analyses follow up
open points of phase 2. As in phase 2, D-029 and D-030 were committed and pushed before any
of their results was computed. Only the format of the input data was inspected beforehand:
the gene names and the number of nuclei in GSE166686, and how many ohnologue pairs map to
them.

### D-029 · Deep genotypes for the unresolved PRJNA552604 pair (2026-11-27) · Active
- **Question.** F468G and F558G have a kinship (0.39) above every pair of different fish but
  below every labelled duplicate (D-028). Is F558G the same fish as F468G, a library that
  mixes RNA from fish 468 with RNA from another fish, or a different fish?
- **Runs and depth.** The first 6 M spots (2 × 150 bp, the phase-1 cap; D-008) of five runs,
  instead of the 0.5 M of D-023:
  - the pair: F468G (SRR9642658) and F558G (SRR9642629);
  - a different fish of the same dataset, as a calibration: F493G (SRR9642652);
  - the GSE179972 duplicate of D-028, as a calibration of a duplicate: d00_F4 (SRR15110213)
    and d00_F5 (SRR15110214).
- **Reads to counts.** As D-023: fastp, bwa-mem2 against one transcript per gene plus
  NC_001960.1, MAPQ ≥ 30, allele depths at the 52,193 committed candidate sites
  (`results/genotype/candidate_sites.tsv.gz`). The alignment regions are the transcripts
  that carry candidate sites, because the target-gene TPM tables of D-023 are not committed.
  Sites removed as paralogues in D-023 (heterozygous in more than 70% of calls) are left out.
- **Test, for an ordered pair X → Y.** Sites where both runs have depth ≥ 20 and X is
  homozygous (other-allele fraction ≤ 0.02). In Y, k of n reads carry the allele that X
  lacks. Model: k ~ Binomial(n, p), where p is a mixture of five components with free
  weights: e (sequencing error, 0 ≤ e ≤ 0.02), α/2 + e and α + e (a second fish Z, present at
  share α ≤ 0.35, heterozygous or homozygous for the other allele), and 0.5 and 1 − e (Y is a
  different fish, heterozygous or homozygous for the other allele). Fitted by maximum
  likelihood; α gets a 95% profile-likelihood interval. The "foreign weight" is the weight of
  the 0.5 and 1 − e components.
- **Decision rules, per ordered pair.**
  - *Different fish:* foreign weight ≥ 0.05.
  - *Same fish, clean:* foreign weight < 0.02 and the upper limit of α below 0.03.
  - *Same fish with a second fish mixed in:* foreign weight < 0.02 and the lower limit of α
    above 0.03. Then α is the share of the second fish's RNA.
  - Anything else is reported as unresolved.
- **Expected calibrations.** d00_F4 ↔ d00_F5: same fish, clean, in both directions.
  F468G → F493G: different fish. If a calibration fails, the pair is not interpreted.
- **Predictions for the pair.** None is made; the three outcomes are equally open. If F558G
  is a mixed library, the test in the other direction (F558G → F468G) should find F468G
  clean.
- **Deviation (2026-11-27, before any of the five runs was aligned).** Tests on simulated
  data showed that with free weights α has no upper limit when there is no second fish: a
  component with zero weight can sit at any α, so the profile likelihood is flat and the
  rule "upper limit of α below 0.03" can never be met. The second fish Z is therefore
  modelled as a fish of the same population: at X-homozygous sites it is heterozygous at a
  rate h and homozygous for the other allele at a rate g, both measured in the calibration
  pair of two different fish (F468G → F493G, weights of the 0.5 and 1 − e components) and
  used for every pair. The error, α and the different-fish weights stay free. The
  simulations then recover a clean duplicate, a 20% mixture and a different fish
  (`tests/test_phase2b.py`).

### D-030 · Do Ss4R copies divide the gill's cell types, and does that explain their responses? (2026-11-27) · Active
- **Question.** D-024 found that the two copies of an Ss4R ohnologue pair mostly respond
  alike, and that where they differ, the difference replicates between studies, most
  strongly for seawater. Bulk RNA cannot tell whether a copy difference arises inside the
  same cells (regulatory divergence) or because the copies are expressed in different cell
  types whose proportions change (cell-type partitioning). A single-nucleus atlas of the
  gill can.
- **Data.** GSE166686 (West et al. 2021, PMC8129531): eight 10x Chromium v3 single-nucleus
  libraries of gill, two fish at each of four states. T1: parr in fresh water under constant
  light; T2: after eight weeks of short days; T3: after eight more weeks of constant light
  (smolts, fresh water); T4: smolts 24 h after transfer to seawater. The deposited files are
  gene × nucleus count matrices from Cell Ranger against ICSASG_v2 with the NCBI annotation
  (`GSE166686_RAW.tar`, MD5 1ccf293f09badee905acde92af2fe2c4).
- **Gene mapping.** ICSASG_v2 gene names are matched to the GTF of GCF_000233375.1 (Seurat
  replaces "_" with "-"), and through NCBI GeneID to the fSalSal1 genes of D-024. A
  fSalSal1 symbol with more than one GeneID is dropped.
- **Nuclei and clusters** (scanpy, `envs/lock/sgr-sc.linux-64.explicit.txt`).
  - Nuclei with fewer than 200 detected genes, or more than the 99.5th percentile, are
    removed; genes detected in fewer than 10 nuclei are removed.
  - Counts per 10,000, log1p; 2,000 highly variable genes (flavor "seurat", by sample); 30
    principal components; Harmony on sample; 15 neighbours; Leiden at resolution 1.0, seed 0.
  - Clusters with fewer than 50 nuclei are not used.
  - Ionocyte (mitochondrion-rich cell) clusters are those whose mean marker score is at
    least half that of the highest cluster. The markers are the seawater genes of D-011:
    every gene whose RefSeq product is sodium/potassium-transporting ATPase subunit
    alpha-1, cystic fibrosis transmembrane conductance regulator I or II, or solute carrier
    family 12 member 2. The score of a nucleus is the mean z-scored log expression of the
    markers.
- **Profiles.** For each gene and cluster, the mean counts per 10,000 over the fresh-water
  nuclei (T1-T3): μ(g, c). Cluster proportions per fish, π(c), averaged over the two fish
  of a state.
- **Eligible pairs.** Separable pairs of D-024 whose two copies both map, each with at least
  50 UMIs and at least 20 nuclei with a count.
- **H-C1, partitioning (descriptive).** The copy profile similarity of a pair is the Pearson
  correlation of log(1 + μ) of its two copies across the clusters. The reliability of a gene
  is the same correlation between its profiles in fish 1 and fish 2 of each state. A pair is
  partitioned if its copy similarity is below the lower reliability of its two copies.
  Reported: the share of partitioned pairs, with a bootstrap 95% interval.
- **H-C2, partitioning and co-response.** Across eligible pairs, copy profile similarity is
  positively associated with the bulk co-response of D-024 (the correlation of the two
  copies' Wald statistics across 24 contrasts): partial Spearman correlation, controlling
  for the snRNA mean expression of the pair and the protein identity of the copies,
  ρ > 0 at p < 0.05.
- **H-C3, composition predicts the seawater copy differences (main test).**
  - The composition-only seawater response of a gene is
    LFC_comp(g) = log2[Σ_c π_c(T4) μ(g, c) / Σ_c π_c(T3) μ(g, c)], with 0.01 added to each
    sum. For a pair, Δ_comp = LFC_comp(copy A) − LFC_comp(copy B), as in D-024.
  - Prediction: Δ_comp correlates positively with the bulk copy difference Δ of both
    pre-specified seawater contrasts (PRJNA816922 SW_control_vs_FW_control and E-MTAB-8276
    SW_vs_FW): Spearman ρ > 0 with a label-swap permutation p < 0.05 (10,000 permutations,
    as in D-024), in each contrast.
  - Specificity: of the 24 contrasts of D-024, the two seawater contrasts rank among the six
    with the highest ρ(Δ_comp, Δ).
  - Direction: of the seawater pairs whose copy difference replicated in D-024
    (`results/ohnologues/replicated_divergent_pairs.tsv`, seawater, separable), more than
    half have Δ_comp of the same sign as their bulk Δ (one-sided binomial p < 0.05).
  - Positive control, first: across genes, LFC_comp correlates positively with the bulk
    seawater log2 fold change in both contrasts. If it does not, H-C3 is not interpreted.
- **Decomposition (descriptive).** The snRNA pseudo-bulk response of T4 against T3 (mean
  counts per 10,000 over all nuclei of the state) is split into the composition part above
  and a within-cluster remainder. Each part's Δ is correlated with the bulk Δ, and both are
  set against the replication ceiling of D-024 (ρ = 0.35 between the two seawater studies).
- **Limits stated in advance.** Nuclei, not cells: nuclear RNA differs from cytoplasmic RNA.
  Two fish per state. Cell Ranger discards multi-mapped reads, so the most similar copies are
  under-counted (hence the separable-pair restriction and the UMI threshold). The atlas fish
  differ in stock and rearing from the bulk studies. T4 has fish 24 h after seawater
  transfer, so T3 → T4 shares the duration of the two bulk seawater tests but not their
  stocks.

### D-031 · Outcome of phase 2b (2026-11-27) · Active
- **D-030, cell-type partitioning** (`results/cell_partition/`).
  - *Atlas.* 19,610 of 19,709 nuclei pass quality control; 29,267 deposited genes map to
    fSalSal1; 23 Leiden clusters (76 to 2,673 nuclei), all used. The marker rule picks two
    ionocyte clusters (2 and 17). Implementation detail fixed while coding: exact
    neighbours (scikit-learn), because the approximate search of scanpy 1.11.4 fails with
    these library versions.
  - *H-C1 (descriptive).* Of 4,640 eligible pairs, 46.9% (95% interval 45.4–48.2%) are
    partitioned among the clusters beyond split-half noise.
  - *H-C2 holds.* Copy profile similarity predicts bulk co-response: partial Spearman
    ρ = 0.24, p = 4 × 10⁻⁵⁵, 4,035 pairs.
  - *H-C3 is not interpreted.* Its positive control failed: across genes, the
    composition-only seawater response correlates with the bulk seawater response at
    ρ = −0.04 (USA) and +0.09 (Norway), where both had to be positive. The main test was
    null as well: ρ = −0.03 (p = 0.12) and +0.01 (p = 0.69); ranks 16 and 10 of 24;
    19 of 44 replicated pairs of the same sign (p = 0.85). The ionocyte share is 11.6% at
    T3 and 12.0% at T4, so composition does not change in 24 h, and the atlas's own T4
    against T3 response does not resemble the bulk studies (gene-level ρ = 0.02 and 0.05).
  - *Added after the results were seen.* Replicated seawater pairs are partitioned
    somewhat more often (61% against 47%, Fisher p = 0.07). The copies' ionocyte share
    tracks the copy differences of the disease contrasts (ρ = −0.04 to −0.11), but at the
    gene level the direction differs between studies; this is reported as a hypothesis.
- **D-029, the PRJNA552604 pair** (`results/genotype/mixture/`).
  - *Pre-registered depth (≥ 20).* The different-fish calibration passes. The duplicate
    calibration fails: α = 0.030 and 0.035 instead of an upper limit below 0.03, because
    site-specific noise looks like a second fish at about 3%. By the rule of D-029, the
    pair is not interpreted. Its numbers: F468G → F558G α = 0.225 (0.225–0.23), foreign
    weight 0.016; F558G → F468G α = 0.030.
  - *Post hoc (depth ≥ 50 in both runs).* The noise floor falls to α = 0.025 and both
    calibrations pass. F468G → F558G: second fish mixed in, α = 0.22; F558G → F468G: same
    fish, clean, α = 0.025.
  - *Reading.* The library labelled F558G carries fish 468's genome with about 22% of a
    second fish's RNA, which explains its kinship of 0.39 and its excess heterozygosity
    (D-028). The second fish is not identified. This is a post hoc reading.
  - *Decision.* The PRJNA552604 analyses are not changed: the leave-one-out check of D-028
    shows that the pair does not drive them. The finding joins the evidence that the owner
    may send to the authors (`HANDOFF.md`).
- **Reproducibility.** The RefSeq transcript FASTA was rebuilt from the pinned BLAST snapshot
  in a fresh container; its manifest is identical to the committed one (accessions and
  sequence MD5s of all 96,661 records). The rebuild also exposed a gap: the exact lock file of
  `sgr-r` lacked R.utils, which `envs/sgr-r.yml` lists and `data.table` needs to read
  gzipped tables, so the end-to-end test failed in the fresh container. The lock now
  includes r-r.utils 2.13.0 and its two dependencies, nothing else changed, and all 90 tests
  pass.

### D-032 · Which fish is mixed into F558G? (2026-12-03) · Active
- **Question.** D-031 found that the library F558G carries fish 468's genome with about 22%
  of a second fish's RNA. Is the second fish one of the other 21 sequenced PRJNA552604 fish?
  If none matches, it is an unsequenced fish, possibly fish 558 itself, whose only library is
  F558G. Written and committed before any candidate run was aligned.
- **Candidates.** The other 21 PRJNA552604 runs: F493G at the 6 M spots of D-029, and 20 runs
  at their first 3 M spots, processed exactly as in D-029 (allele depths at the 52,193
  candidate sites). Genotypes are called with the rules of D-023 (depth ≥ 8).
- **Sites.** As in D-029, at the pre-registered depth: X = F468G homozygous (other-allele
  fraction ≤ 0.02), depth ≥ 20 in X and in Y = F558G, paralogue sites removed. k of n reads of
  F558G carry the allele that X lacks.
- **Score of a candidate Z,** on the sites where Z has a genotype g (copies of the allele X
  lacks):
  - candidate model: k ~ Binomial(n, e + α·g/2), with α (0 to 0.5) and e (0.0005 to 0.02)
    fitted by maximum likelihood on grids;
  - population model on the same sites: the D-029 mixture, with the second fish
    heterozygous at rate h and homozygous at rate g₂ (0.083 and 0.018, from D-029), α and e
    fitted;
  - score: LLR = log-likelihood of the candidate model minus that of the population model.
    The second fish's own genotypes predict the reads far better than population rates;
    any other fish predicts them worse.
- **Decision rule.** A candidate is identified if its LLR is at least 20, exceeds every other
  candidate's by at least 20, and its α lies between 0.15 and 0.30. Otherwise the second
  fish is reported as not among the sequenced fish.
- **Controls, computed first; the result is interpreted only if both pass.**
  - *Positive:* a synthetic library of 80% F468G and 20% F493G (k drawn per site from the
    mixed allele fractions, at F558G's depth), scored with F493G's genotypes taken from a 50%
    binomial thinning of its counts (the depth of the other candidates). F493G must be
    identified.
  - *Negative:* the same with 20% of d00_F4 (GSE179972), which is not among the candidates.
    No candidate may be identified.

### D-033 · Outcome of D-032 (2026-12-03) · Active
- **Controls pass** (`results/genotype/mixture/source_scores.tsv`, `source_summary.json`).
  - Positive: in the synthetic library of 80% F468G and 20% F493G, F493G is identified with
    LLR = +1,669 and α = 0.19; the next candidate scores −8,162.
  - Negative: with 20% of the Irish fish d00_F4, no candidate is identified; the best scores
    −8,201.
- **F558G: the second fish is not among the sequenced fish.** On 7,030 informative sites,
  every one of the 21 candidates predicts the reads of F558G far worse than population rates
  do: LLR −18,766 (F559G) to −30,330. The second fish is therefore an unsequenced fish. Fish
  558, whose only library is F558G, is the simplest candidate, but the data cannot show it.
- **What the library F558G is.** About 78% of its RNA is fish 468's and about 22% another
  fish's (D-031), and that fish is none of the other 21 libraries. It does not represent fish
  558 alone, whichever fish the minor share comes from.
- **No change to the analyses** (the leave-one-out check of D-028 stands). The finding is
  added to the evidence for the authors (`HANDOFF.md`).

### D-034 · Move the project to its own repository (2026-12-08) · Active
- **Decision:** at the owner's request the project leaves the portfolio repository and becomes
  its own repository, `NischayMehta403/salmon-gill-rnaseq`. The contents of
  `research/salmon-gill-rnaseq/` are now the repository root; nothing else from the portfolio
  repository comes along. Supersedes D-001.
- **History:** the history of the folder was carried over with
  `git filter-branch --subdirectory-filter`, and the team files below were removed from every
  commit. Each commit keeps its message and dates but gets a new ID. The commits cited as
  proof that analyses were fixed before their results map as follows; the documents now cite
  the new IDs.

  | Commit | Old ID | New ID |
  |---|---|---|
  | Phase-2 pre-registration (D-020 to D-026) | `12de167` | `a007ece` |
  | Phase-2b pre-registration (D-029, D-030) | `0905c5a` | `7168103` |
  | D-029 model deviation, before any run | `c40bc5f` | `ef6efe6` |
  | D-032 pre-registration | `e71fe75` | `3f63b94` |

- **Team files left out:** the repository is public, and the team's internal notes
  (`data/external/team_drive_logs/`) and original proposal
  (`docs/original_proposal_2026-06-01.md`) contain team members' handles and internal
  discussion. At the owner's choice they are not in this repository, not even in its history;
  they stay in the portfolio repository's branch. No code, test or result uses them.
- **Paths:** commands are run from the repository root. All paths in the code were already
  relative to the project folder, so no code changed; only comments and documents that named
  `research/salmon-gill-rnaseq` were updated.
- **Cost:** the old IDs can be looked up only in the portfolio repository's branch, which is
  no longer updated. If that branch is deleted, the old IDs go with it; the dates in this
  history are the same.
