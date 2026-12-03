# Methods and limitations

> AI-assisted document (DECISIONS.md D-007). It describes what the code in this repository
> does. Parameter values are quoted from the code and configuration files named in each
> section.

## 1. Overview

```
SRA metadata snapshot --> gill inventory --> screening rubric --> 7 + 1 datasets, 236 runs
                                                                         |
RefSeq S. salar transcripts (BLAST DB snapshot) --> Salmon index         |
                                                         \               v
SRA reads (AWS open data) --> first 6 M spots --> fastp --> Salmon --> tximport
     --> DESeq2 within each study --> DIAMOND orthologues --> fgsea (MSigDB v7.5.1)
     --> pathway-level comparison across studies (descriptive; no pooling of counts)
```

The analysis is orchestrated by Snakemake (`workflow/Snakefile`). Each dataset is run in turn
by `workflow/run_staged.sh`. Configuration lives in `config/config.yaml` and
`config/analyses/*.yaml`.

## 2. Discovery, screening and verification

See `docs/screening_report.md` (rubric, funnel and classes) and
`docs/data_access_and_provenance.md` (sources, snapshots and checksums). Evidence levels
V0–V3 are defined in DECISIONS.md D-006.

## 3. Sample sheets and label recovery

`src/sgr/samplesheets.py` builds one sheet per dataset (`data/curated/sample_sheets/`), with
one sequencing run per biological sample. Every label has a stated source. A run that cannot
be attributed is written to `<dataset>.excluded.tsv` with its reason.

- **SRA attributes.** E-MTAB-8855 (site, PGD score), E-MTAB-8276 (photoperiod, salinity,
  time; cross-checked against library names), PRJNA852873 (rearing, stimulation, tank, sex),
  PRJNA816922 (salinity, stressor) and PRJNA1244153 (tissue status).
- **GSE179972.** The SRA records carry no time-point labels. Runs were matched one-to-one to
  Table S1 of Talbot et al. (2021) by exact read-pair count (`src/sgr/sample_maps.py`).
  All 30 runs matched uniquely.
- **GSE166760.** Runs were matched to Table 1 of Botwright et al. (2021) by read count
  (0.01 M precision, one-to-one). Three "gill AGD lesion" runs absent from the paper's library
  table were excluded, as probable derived data (pseudo-replicates).

## 4. Reference transcriptome and gene annotation (D-004, D-009)

- **Transcripts.**
  - 96,661 *S. salar* RefSeq transcripts (taxid 8030) were decoded from the NCBI `refseq_rna`
    BLAST database snapshot `2026-10-22-01-05-01` (volumes dated 14 Oct 2026) by
    `src/sgr/blastdb.py`, which was validated against `blastdbcmd`.
  - They cover 50,564 genes: mRNA 84,544, ncRNA 6,795, misc_RNA 3,406, rRNA 1,663, partial
    mRNA 205, nuclear-encoded mitochondrial mRNA 48.
  - By class: XM 81,251, XR 11,864, NM 3,546.
- **Transcript-to-gene table.** Built from the RefSeq titles (`src/sgr/reference.py`). Every
  title was parsed.
- **Index.** Salmon 2.8.0, k = 31, transcripts only. No genome decoys were used, because the
  genome FASTA was not reachable (§10).
- **Not quantified at gene level.** rRNA genes (molecule type `rRNA`) are removed before
  differential expression.

## 5. Read processing and quantification (`workflow/scripts/quantify_run.sh`; D-008)

1. The run archive is downloaded from the AWS open-data mirror. Runs over 5 GB are streamed
   instead.
2. The **first 6,000,000 spots** are read with `fastq-dump --split-spot --skip-technical -X`
   (sra-tools 3.4.1). Runs with fewer spots are used whole.
3. fastp 1.4.0 runs with default adapter, quality and length filtering on interleaved input
   (paired-end) or plain input (single-end), writing uncompressed temporary FASTQ.
4. Salmon 2.8.0 quantifies in selective-alignment mode, with automatic library-type detection
   (`-l A`) and **no** GC or sequence-bias models. In a benchmark these models gave no
   gene-level gain at four times the cost (`results/qc/benchmark_salmon_modes.tsv`).
5. Per-run QC (`src/sgr/qc.py`) collects fastp and Salmon metrics. A run is flagged when:
   - mapping rate < 50%;
   - Q30 after filtering < 0.80;
   - more than 20% of reads are removed;
   - its inferred library type differs from the dataset majority.

   Flagged runs are reported, not silently dropped.
6. **Tissue identity** (`src/sgr/tissue_check.py`; D-013). Every run is scored with two a
   priori marker panels (`config/tissue_markers.yaml`): hepatocyte plasma-protein genes
   (liver) and gill ionocyte transporters (gill). A run is flagged when the liver panel
   exceeds 1% of transcripts or exceeds the gill panel. A flagged run leaves an analysis only
   through a documented `exclude_samples` entry. Four GSE179972 runs were excluded this way.
   The same table reports each run's share of reads assigned to rRNA transcripts, a measure
   of library preparation that lowers effective depth (rRNA genes are dropped before DE).
7. **Library profile** (`workflow/position_bias.sh`, `src/sgr/position_bias.py`; D-015).
   For the first run of each dataset, 300,000 spots are mapped with `--writeMappings` to
   record strandedness and where reads start along transcripts of at least 2 kb. A run with
   more than half of its read starts in the last 500 nt is classed as 3'-end
   (`results/qc/position_bias.tsv`). Only PRJNA816922 is 3'-end.

## 6. Within-study differential expression (`workflow/scripts/deseq2_within_study.R`)

- **Counts.** tximport 1.38.2 gives gene-level counts with average-transcript-length offsets
  (`DESeqDataSetFromTximport`). The 3'-end library PRJNA816922 is analysed without the offset
  (`length_offset: false`; `DESeqDataSetFromMatrix` on the summed counts), as tximport
  recommends for 3'-tagged data (D-015).
- **Filtering.** rRNA genes are removed. A gene is kept if it has at least 10 counts in at
  least *n* samples, where *n* is the smallest design group (`min_group_size` in each spec).
- **Testing.** DESeq2 1.50.2 Wald tests, with Benjamini-Hochberg adjustment and
  independent-filtering α = 0.05.
  - Every contrast is refitted with its denominator as the reference level. apeglm 1.32.0 then
    shrinks exactly the coefficient being reported.
  - Both the MLE and the shrunken log2 fold change are written. DEG counts use padj < 0.05,
    and are also reported with |log2FC (MLE)| > 1.
  - Tables are written with six significant digits and sorted by adjusted p-value, with
    missing values last (D-014). A missing p-value marks a Cook's-distance outlier gene; a
    missing adjusted p-value with a p-value present marks a gene removed by independent
    filtering.
- **Exploration.** PCA on the blind variance-stabilised data, using the 2,000 most variable
  genes.
- **Reproducibility.** The R seed is 20261028, and `sessionInfo()` is saved with each result.

| Dataset | Samples | Layout | Design | Contrasts (numerator vs reference) |
|---|---|---|---|---|
| E-MTAB-8276 | 35 | single, 101 bp total | `~ day + salinity` | SW vs FW; d110 vs d068 |
| E-MTAB-8855 | 44 | paired, 100 bp total | `~ pgd + site` | B vs A; C vs A; C vs B; PGD3 vs PGD1 |
| GSE166760 | 11 | paired, 300 bp total | `~ group` | distal vs naive; lesion vs naive; lesion vs distal |
| GSE179972 | 26 of 30 | paired, 300 bp total | `~ dpi` | d04 vs d00; d07 vs d00 (n = 2); d14 vs d00; d16 vs d00 |
| PRJNA1244153 | 9 | paired, 242-270 bp total | `~ group` | CGDndt vs Control; CGDdt vs Control; CGDdt vs CGDndt |
| PRJNA816922 | 35 | single, 101 bp total, 3'-end | `~ group` | SW_control vs FW_control; FW_stress vs FW_control; SW_stress vs SW_control |
| PRJNA852873 | 24 | paired, 300 bp total | `~ tank + group` | RAS_polyIC vs RAS_control; LOCH_polyIC vs LOCH_control; LOCH_control vs RAS_control; LOCH_polyIC vs RAS_polyIC |
| PRJNA1116796 (exploratory, D-019) | 16 of 48 | paired, 202 bp total | `~ salinity` | SW vs FW (vehicle samples); peptides within fish in a secondary analysis (`~ fish + treatment`) |

Design notes:
- In E-MTAB-8855, **site** is a composite of marine farm, freshwater hatchery, sampling date
  and water temperature (Król et al. 2020). A site contrast is therefore a farm effect, not a
  pure geographic one.
- In PRJNA852873, tank is a balanced block (2 fish per group per tank).
- In PRJNA1116796, each fish gave three gill samples that were treated ex vivo (vehicle,
  urocortin-3, CRF-a). Salinity is therefore compared on the vehicle samples only, between
  fish. The BioSample collection dates look like placeholders and are not used (D-019).
- In GSE179972, infection is confounded with time in the trial: there are no time-matched
  uninfected controls. Four of the six 7 dpi runs have a liver expression profile and are
  excluded (D-013), so the 7 dpi contrast rests on two fish. The all-30 analysis is a
  sensitivity analysis.

## 7. Orthology and pathway enrichment

- **Proteins.**
  - Salmon: one protein per gene, translated from the longest open reading frame of the gene's
    NM/XM transcripts, giving 42,519 genes with a protein.
  - Human: the same procedure applied to RefSeq Select transcripts, giving 19,484 sequences.
- **Orthology.**
  - DIAMOND 2.2.8 `blastp --sensitive` (e ≤ 1e-5, best hit) gave 38,059 salmon genes with any
    hit.
  - Filtering hits to e ≤ 1e-10 and query coverage ≥ 50% kept 34,336 genes. These map to
    13,345 human genes, a median of 2 salmon genes per human gene, as expected after the
    salmonid genome duplication.
  - Reciprocal best hits (12,644) are recorded, but are not required.
  - Counts come from `results/tables/orthology_summary.json` (the pipeline run). An earlier
    run on the same proteins gave counts that differ by 1-3 genes: multithreaded DIAMOND is
    not bit-reproducible. The committed table `results/tables/salmon_to_human_orthologs.tsv.gz`
    is the one used for every enrichment.
- **Ranking.** Salmon genes are ranked by the DESeq2 Wald statistic and collapsed to one
  value per human gene, by largest |stat|. Mean-collapse is a sensitivity option.
- **Enrichment.** fgsea 1.36.2 (multilevel, `eps = 0`, gene-set size 15–500) against MSigDB
  v7.5.1 Hallmark (50 sets), GO:BP (7,658) and Reactome (1,615), as exported by msigdbr 7.5.1.
  Benjamini-Hochberg adjustment is applied within each collection and contrast.

## 8. Cross-study synthesis and confounding (`workflow/scripts/cross_study_synthesis.py`)

- **No count pooling and no batch correction across studies.** A rank check on the design
  matrix shows region is not estimable once study is in the model
  (`results/synthesis/region_study_aliasing.json`): each dataset belongs to exactly one region.
  Batch correction would either remove any regional signal or invent one (Nygaard et al. 2016).
- **Pathway-level comparison.**
  - Hallmark NES values from every within-study contrast of the eight main analyses (the
    seven datasets plus the exploratory Canadian one) form one matrix of 24 contrasts.
  - Sensitivity and secondary analyses are kept out of it, so that near-duplicate variants of
    one study do not enter the cross-study background.
  - Pairs of contrasts are compared by Spearman correlation of NES, and by sign agreement
    among pathways significant in both (padj < 0.05).
  - The comparison is descriptive. Theme pairs (`docs/screening_report.md` §4) are compared
    like for like, and agreement in direction is reported without a cross-study p-value.
  - Hallmark gene sets share genes, so NES values are not independent across pathways and
    the Spearman p-value is optimistic. Each theme pair's correlation is therefore also ranked
    against every cross-study pair of contrasts (`cross_study_pairs_rho_ge` of
    `cross_study_pairs` in `results/synthesis/theme_pairs.tsv`). A pair asking the same
    biological question should correlate more strongly than unrelated pairs. If it does not,
    the shared signal is a generic gill response rather than a theme-specific one.
- **Marker genes in the seawater pair.** For the seawater theme pair, the DE statistics of
  canonical gill ionocyte genes are tabulated for both contrasts
  (`results/synthesis/theme_marker_genes.tsv`): the six Na+/K+-ATPase alpha-1 paralogues,
  CFTR I and II, and NKCC1 (`slc12a2`). The list was added after the within-study results were
  seen, so it is a positive control and not part of the D-011 pre-specification.
- **Variance partition (illustration).** Counts merged on shared genes are converted to
  log-CPM, and PCA is run on the 2,000 most variable genes. For each component the code
  reports the variance explained by study and the additional variance explained by the
  within-study condition.

## 9. Validation

- **Synthetic end-to-end test** (`tests/test_pipeline_e2e.py`). A random 60-gene
  transcriptome is generated (80 transcripts; every third gene has two isoforms). Paired-end
  reads (60,000 pairs, 2 × 75 bp) are simulated for two groups of three samples, with 16 genes
  planted up or down fourfold. The real quantification script and DESeq2/fgsea code are run
  on these reads. The test requires:
  - at least 14 of the 16 planted genes recovered at padj < 0.05;
  - at most 2 false positives;
  - a median log2FC near 2;
  - enrichment of the planted gene set.
- **Unit tests** cover the BLAST database decoder (round trip through `makeblastdb`), title
  parsing, gill detection, label matching (one-to-one enforcement), screening gates and class
  rules, and QC flags.
- **Replication checks against the publications.**
  - DEG counts and directions are compared with Król et al. 2020 (E-MTAB-8855) and Talbot
    et al. 2021 (GSE179972), where the papers report comparable contrasts.
  - Differences are expected: reference assembly, depth (6 M spots), quantifier and model all
    differ. Large discrepancies are investigated, not tuned away.
- **Sensitivity analyses fixed in advance** (D-012).
  - Depth: 2 M and 6 M spots vs full depth for one run.
  - PRJNA852873 without the outlier sample A25, which the authors excluded.
  - Mean-collapse instead of max-|stat| in enrichment.
  - E-MTAB-8276 seawater response on each sampling day separately.
- **Sensitivity analyses added after the results were seen**, and reported as such.
  - GSE179972 with all 30 runs, including the four with a liver profile (D-013).
  - PRJNA816922 with the tximport length offset (the main analysis has none; D-015).
  - E-MTAB-8855 without its PCA outlier S44 (D-016).
  - PRJNA852873 with sex as a covariate (D-017).
  - GSE166760 lesion vs distal, paired within fish (D-018).
  - Theme-pair variants (`theme_pair_variants` in `config/synthesis.yaml`;
    `results/synthesis/theme_pair_robustness.tsv`): mean-collapse enrichment, other time
    points or tissues of the same studies, and the outlier-free and all-run versions above.

## 10. Limitations

1. **Region is aliased with study.**
   - Each region is represented by different laboratories, stocks, life stages, disease
     models, sample types and sequencing set-ups.
   - No analysis here can attribute a difference to geography. Cross-region statements are
     limited to whether similar biological contrasts give similar pathway directions.
2. **Geographic evidence is weak for most public data.**
   - 21 of the 38 gill projects have none.
   - For the reprocessed datasets, region was confirmed against the papers and the GEO
     records in phase 2 (D-027).
3. **Biological contrasts are only partly matched.** The two seawater contrasts differ:
   - E-MTAB-8276 is a 24 h challenge.
   - PRJNA816922 is also a 24 h test (abstract of Monette & Velotta 2022), but the fish,
     stage and protocol differ.

   The AGD pair compares a whole-arch time course with lesion biopsies. The gill disease pair
   compares a PGD score with damaged vs non-damaged tissue.
4. **Reduced depth.**
   - Only the first 6 M spots are used, so power for low-count genes is lower than in the
     original studies.
   - The first spots are not a random sample of the run. Tile effects on quality are possible,
     although transcript composition should not depend on read order.
   - The depth sensitivity check covers a single run (SRR15110210; 23.5 M fragments at full
     depth, `results/qc/subsampling_sensitivity/SRR15110210_depth_summary.tsv`). At the 6 M
     cap, log-CPM agrees with full depth at Pearson r = 0.991 overall. Agreement is 0.995 in
     the top expression quartile and 0.74 in the bottom one. About 20% of genes with at least
     10 reads at full depth fall below 10 reads.
5. **Reference.**
   - The RefSeq transcriptome was quantified without genome decoys, so intronic or
     intergenic reads can be assigned to similar transcripts. Mapping rates are therefore not
     directly comparable with decoy-aware pipelines.
   - The original studies used ICSASG_v2, so gene identifiers differ and published gene lists
     are compared only by count and direction.
6. **Ohnologues and orthology.**
   - About two salmon genes map to each human gene, and collapsing them by the largest
     |stat| favours extreme values.
   - Genes without a filtered human orthologue are invisible to the pathway analysis. That is
     8,183 of the 42,519 genes with a protein (19%), plus the 8,045 genes without one
     (non-coding).
   - Human gene sets may describe gill biology poorly, for example ionocyte or mucous-cell
     programmes.
7. **Technical heterogeneity.** Layouts and read lengths differ (single-end 101 bp to
   paired-end 2 × 150 bp). So do library preparations: unstranded, stranded, and one 3'-end
   protocol (PRJNA816922, D-015) with 12-24% of reads on rRNA. Sample types differ too
   (arch, filament, biopsy, lesion). Salmon's length correction was left on for the 3'-end
   library. Within-study contrasts are unaffected, but this
   heterogeneity is a further reason not to compare absolute expression across studies.
8. **Small groups.**
   - GSE166760 has 3–4 fish per group and GSE293344 has 3, so power is low and null results
     are uninformative.
   - In the GSE179972 time course, each time point has different fish and there are no
     time-matched controls.
9. **Metadata verification.**
   - GEO, ENA and ArrayExpress pages were not accessible. Labels come from SRA attributes and
     published tables.
   - Labels were checked against GEO and ArrayExpress in phase 2: 132 of 132 identical
     (D-027). The remaining open items are in `HANDOFF.md` §3.
   - Curation and scoring were done by an AI assistant and have not been double-scored.
10. **Snapshot dependence.** The SRA metadata and BLAST snapshots are pinned. Newer
    submissions and newer annotation releases are not included.
11. **Sample identity in public records.**
    - Four GSE179972 runs labelled gill have a liver profile (D-013). The tissue check screens
      only for liver material against gill markers.
    - The check would not detect a swap between two gill samples, for example a wrong
      time-point label, or contamination by other tissues.
    - Labels recovered by read-count matching (GSE179972, GSE166760) are only as correct as
      the published tables they match.
12. **Analyses added after the results were seen.** Five sensitivity analyses, the seawater
    marker genes and the theme-pair variants were defined after the main results had been
    inspected. They test the robustness of what was found and are labelled as post hoc. The
    Canadian dataset was also added afterwards, and its cross-study comparisons are
    exploratory (D-019). Only the three theme pairs and the four D-012 analyses were fixed in
    advance.

## 10a. Phase-2 methods (D-020 to D-033)

Each analysis was specified in `DECISIONS.md` before it was run; results are in
`docs/phase2_report.md`.

| Analysis | Code | Inputs | Key settings |
|---|---|---|---|
| Record verification | `src/sgr/records.py`, `config/record_claims.yaml` | GEO, ArrayExpress, BioProject, PubMed, Dryad, PMC, Aberdeen repository | a claim is confirmed only if its regular expression matches the named record; labels compared sample by sample |
| Authors' matrix and reference release | `src/sgr/external_checks.py` | GEO supplementary counts of GSE179972; RefSeq RNA files of two releases | liver and gill panels of D-013; accession, version and MD5 |
| Ninth dataset | `config/analyses/PRJNA552604.yaml` | Robledo et al. 2020 Additional file 3 | design `~ condition`; not part of the phase-1 synthesis |
| Genotypes | `workflow/run_genotypes.sh`, `src/sgr/genotype.py` | 259 runs, AWS SRA mirror | bwa-mem2 to one transcript per gene plus NC_001960.1; MAPQ ≥ 30; 300 Mb per panel run, 150 Mb otherwise; depth ≥ 8; KING-robust kinship; post hoc: dataset-specific site sets (call rate ≥ 0.5 in the dataset), labelled duplicates as positive controls, exploratory Hudson's Fst |
| Duplicate check | `workflow/run_duplicate_check.sh`, `src/sgr/duplicate_check.py` | phase-1 DESeq2 specifications | each fish of the affected group left out in turn; significant genes and Spearman ρ of apeglm fold changes against the primary analysis |
| Cell-type partitioning (phase 2b) | `workflow/run_cell_partition.sh`, `src/sgr/cell_partition.py` | GSE166686 gene × nucleus matrices; ICSASG_v2 GTF; fSalSal1 feature table | GeneID mapping; QC 200 genes to the 99.5th percentile; CP10K, log1p; 2,000 HVGs by sample; 30 PCs; Harmony; 15 exact neighbours; Leiden 1.0; clusters ≥ 50 nuclei; ionocyte clusters from the D-011 markers; pairs with ≥ 50 UMIs and ≥ 20 nuclei per copy |
| Mixture test (phase 2b) | `workflow/run_mixture_check.sh`, `src/sgr/mixture.py` | first 6 M spots of five runs | depth ≥ 20 in both runs; X homozygous at ≤ 2% other allele; five-component binomial mixture, second-fish rates from a calibration pair; profile-likelihood interval of α |
| Second fish (phase 2b) | `workflow/run_mixture_source.sh`, `src/sgr/mixture.py` (`identify`) | first 3 M spots of 20 more PRJNA552604 runs | each candidate's genotypes against population rates (log-likelihood ratio); identified at LLR ≥ 20, a margin of 20 and 0.15 ≤ α ≤ 0.30; positive and negative in-silico controls |
| Ss4R ohnologues | `workflow/run_ohnologues.sh`, `src/sgr/ohnologues.py` | RefSeq proteins and feature tables of fSalSal1 and pike fEsoLuc1 | DIAMOND `--sensitive`, E ≤ 1e-10; MCScanX defaults; separability ≤ 5% cross-assignment in three simulated designs; 10,000 label-swap permutations |
| Lesion signature | `src/sgr/lesion_signature.py`, `config/lesion_signature.yaml`, `workflow/scripts/fgsea_signature.R` | phase-1 DESeq2 tables | adjusted p < 0.05 and \|apeglm log2FC\| ≥ 1, at most 500 genes per set; BH over all sets and contrasts |
| Variance ladder and power | `src/sgr/variance_ladder.py`, `config/variance_ladder.yaml` | phase-1 gene counts | method-of-moments components; limma-type moderation (Smyth 2004); power of a site-mean t-test, checked by simulation |
| Tank as unit | `src/sgr/tank_unit.py`, `workflow/scripts/deseq2_counts.R` | PRJNA852873 counts | counts summed over the two fish of each tank and group |

**Phase-2 limitations** (in addition to §10):
13. **Few units for variance components.** Three farms and six tanks. Single-gene components
    are noisy, so only genome-wide summaries are interpreted.
14. **Ohnologue inference.** Bulk RNA cannot separate regulatory from cell-type divergence.
    The most similar pairs are the least separable (74% at ≥ 99.5% protein identity).
15. **Lesion signature.** It passes the replication criterion in most negative controls, so
    it is not lesion-specific.
16. **RNA-seq genotypes.** Allele-specific expression, RNA editing and paralogue errors
    affect calls; the reference is European, so reference bias is expected (homozygous
    non-reference calls are three to four times as common in North American runs). The
    pre-registered site filter kept 246 sites; two identity questions were answered only on
    dataset-specific sites chosen after the primary results (D-023, deviations). There is no
    external reference panel, and the Fst values are exploratory.
17. **Sample identity.** The genotypes found label errors that the repository records share
    (D-028): two GSE179972 controls are one fish, and its four liver-profile runs are from
    4 dpi fish. Phase-1 results were kept, because leaving out a copy of the duplicate
    changes them within the range seen when another control is left out, and the fold
    changes do not move. The fish of E-MTAB-8276 are a
    sibship, so its responses may be specific to one family.
18. **Single-nucleus atlas (phase 2b).** Nuclear RNA differs from whole-cell RNA; there are
    two fish per state; Cell Ranger discards multi-mapped reads, so the most similar copies
    are under-counted and only separable pairs with enough UMIs are used. The atlas stock
    and rearing differ from the bulk studies, and its own 24 h seawater response does not
    resemble theirs, so composition and regulation could not be separated for seawater
    (D-031).

## 11. Software references

Titles and citations below are taken from the PMC records matched by DOI
(`docs/references_verification.tsv`). ✓ means the DOI matches the PMC record or, in phase 2,
a PubMed record; † means the reference could not be checked, so only its DOI is given.
Phase-2 software (bwa-mem2, SAMtools/BCFtools, MCScanX, KING-robust kinship) is cited in
`docs/phase2_report.md`.

- ✓ Camacho et al. 2009. BLAST+: architecture and applications. *BMC Bioinformatics*
  10:421. doi:10.1186/1471-2105-10-421 (PMC2803857).
- ✓ Chen et al. 2018. fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics*
  34(17):i884–90. doi:10.1093/bioinformatics/bty560 (PMC6129281).
- ✓ Patro et al. 2017. Salmon: fast and bias-aware quantification of transcript expression
  using dual-phase inference. *Nat Methods*. doi:10.1038/nmeth.4197 (PMC5600148).
- ✓ Soneson et al. 2015. Differential analyses for RNA-seq: transcript-level estimates
  improve gene-level inferences (tximport). *F1000Research* 4:1521.
  doi:10.12688/f1000research.7563.2 (PMC4712774).
- ✓ Love et al. 2014. Moderated estimation of fold change and dispersion for RNA-seq data
  with DESeq2. *Genome Biol* 15(12):550. doi:10.1186/s13059-014-0550-8 (PMC4302049).
- ✓ Zhu et al. 2019. Heavy-tailed prior distributions for sequence count data: removing the
  noise and preserving large differences (apeglm). *Bioinformatics* 35(12):2084–92.
  doi:10.1093/bioinformatics/bty895 (PMC6581436).
- † Korotkevich et al. fgsea preprint. doi:10.1101/060012.
- ✓ Liberzon et al. 2015. The Molecular Signatures Database (MSigDB) hallmark gene set
  collection. *Cell Syst*. doi:10.1016/j.cels.2015.12.004 (PMC4707969).
- ✓ Buchfink et al. 2021. Sensitive protein alignments at tree-of-life scale using DIAMOND.
  *Nat Methods* 18(4):366–8. doi:10.1038/s41592-021-01101-x (PMC8026399).
- ✓ Mölder et al. 2021. Sustainable data analysis with Snakemake. *F1000Research* 10:33.
  doi:10.12688/f1000research.29032.3 (PMC8114187).
- † Katz et al. 2022. Sequence Read Archive. doi:10.1093/nar/gkab1053.
