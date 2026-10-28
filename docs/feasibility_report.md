# Comparative feasibility analysis of public Atlantic salmon gill RNA-seq datasets across aquaculture regions

*Draft for internal review, 2026-10-28. AI-assisted (Claude Code; DECISIONS.md D-007). Not peer
reviewed, not submitted.*

<!-- RESULTS-PENDING: sections marked "pending" are completed from results/ when the
     analyses finish. Every number must come from a committed table. -->

## Abstract

*(pending)*

## 1. Introduction

The gill is the salmon's main interface with its environment and a leading cause of loss in
marine farming, through amoebic gill disease (AGD), proliferative and complex gill disease,
and the osmotic challenge of seawater transfer. Gill transcriptomes have been published from
most producing regions. That raises a tempting question: do gill responses differ between
aquaculture regions?

Public RNA-seq data could, in principle, answer it without new sampling. But region is a
property of a study, not of a fish. Each region is usually represented by different
laboratories, stocks, life stages, disease models and sequencing protocols, so a naive
cross-study comparison mistakes study effects for geography (Leek et al. 2010; Nygaard et
al. 2016). This report asks what the public data can and cannot support. The literature is
reviewed in `docs/literature_review.md`.

**Objectives.**
1. Inventory every public *S. salar* gill RNA-seq dataset, together with the evidence for
   where its fish came from.
2. Screen the datasets for within-study and cross-study use with a transparent rubric.
3. Reprocess a regionally diverse subset uniformly from raw reads, and test whether the
   reprocessed data reproduce the published findings.
4. Establish formally whether a regional effect is estimable. Where it is not, compare
   like-for-like contrasts across regions descriptively, at the pathway level.
5. Recommend what new data would make a regional comparison possible.

## 2. Methods (summary)

Full methods are in `docs/methods_and_limitations.md`. Provenance is in
`docs/data_access_and_provenance.md`.

- **Discovery.** Every *S. salar* run in the NCBI SRA metadata snapshot of 2026-10-27 was
  scanned (45.0 million runs). A sample counted as gill only when a tissue-describing field
  said so.
- **Screening.**
  - Six pass/fail gates and eleven scored criteria.
  - A geographic-evidence scale that never uses the submitter's institution or the
    sequencing centre.
  - Ordered rules that assign each dataset a comparability class (`config/screening_rubric.yaml`).
- **Reprocessing.**
  - Seven datasets (188 samples, six regions) went through one Snakemake workflow: first
    6 M spots per run, fastp, then Salmon against 96,661 RefSeq *S. salar* transcripts.
  - Genes were summarised with tximport, and DESeq2 tested each study's own design (apeglm
    shrinkage, BH adjustment).
  - Enrichment used fgsea on MSigDB Hallmark, GO:BP and Reactome via DIAMOND human
    orthologues.
- **Replication.** DEG counts were recomputed at the authors' thresholds and compared with
  Król et al. 2020 and Talbot et al. 2021.
- **Cross-study.** A sample-level rank check tested whether region is estimable given study.
  Hallmark NES values were compared for three cross-region theme pairs fixed in advance
  (D-011). A merged PCA measured how much variance study and condition explain.
- **Sensitivity.** Four analyses: depth, outlier exclusion, ohnologue collapse and
  day-specific contrasts (D-012).

## 3. Results

### 3.1 The public record

The snapshot held 28,299 *S. salar* runs, 16,487 of them RNA-seq. Gill tissue was recorded
for **4,942 runs in 38 BioProjects** (4,487 gill BioSamples; Figure 1). Most data by volume
come from two population-scale panels, PRJEB47441 (2,805 libraries) and PRJEB66191 (703).
Neither records design factors.

Geographic evidence is sparse (Figure 3):
- **9 of 38** projects state a site, stock or country in primary text, or name a facility or
  stock in the record.
- **8** carry only a repository country field.
- **21** carry no usable geographic evidence.

Seven regions can be named with some evidence: Norway, Scotland, Ireland, Canada, Australia
(Tasmanian stock), the USA and Chile (second-hand only).

### 3.2 Screening

No project failed the species, gill or data-availability gates (`docs/screening_report.md`):

| Class | Datasets | Gill samples |
|---|---|---|
| C1 within-study location / environment contrast | 5 | see catalogue |
| C2 within-study DE | 17 | see catalogue |
| C3 qualitative only | 16 | – |

The 22 eligible datasets hold 860 gill BioSamples. Only one has a within-study contrast
between **named** locations: E-MTAB-8855, three Scottish farms. Even there, site is bundled
with freshwater hatchery, sampling date and water temperature (Król et al. 2020). The other
four C1 datasets contrast:
- rearing systems (PRJNA852873, RAS vs loch);
- anonymised sites (PRJEB122990);
- unnamed fish sources (PRJNA517818);
- farmed vs wild fish (PRJNA1252754).

### 3.3 Uniform reprocessing and QC

*(pending: `results/qc/*/qc_summary.tsv`, Figure 5)*

### 3.4 Within-study results and replication of published findings

DEG counts are at padj < 0.05 with no fold-change cut-off, unless stated otherwise
(`results/de/*/de_summary.tsv`; Figure 7). Per-dataset reports, with top genes and pathways,
are in `results/reports/`.

*(pending: summary table for all seven datasets, Figures 6–7)*

**Ireland: AGD challenge (GSE179972; 26 of 30 runs).**
- **Exclusion.** Four 7 dpi runs have a liver expression profile and are excluded (§3.3; D-013).
- **Replication of Talbot et al. (2021) at their threshold.** 4 dpi vs 0 dpi gives 5,159 DEGs
  (2,031 up, 3,128 down), against 4,838 published (1,853 up, 2,985 down), a ratio of 1.07
  (`results/tables/replication_checks.tsv`). The share of up-regulated genes is below one half
  at 4, 14 and 16 dpi (0.39, 0.44 and 0.40), as in the paper (0.38, 0.48 and 0.45).
- **7 dpi.** The published shift towards up-regulation at 7 dpi (59.6% up) is not seen
  without the liver-profile runs. With two fish, 7 dpi gives 282 DEGs, 38% of them up. With
  all 30 runs (sensitivity analysis) it gives *(pending)* DEGs.
- **Pathways.** Every time point shows the same direction: oxidative phosphorylation, MYC
  targets, mTORC1 signalling and the unfolded protein response are lower than at 0 dpi, and
  myogenesis is higher. Only 0 dpi fish were sequenced as controls, so these shifts combine
  infection with time in the trial.

**USA: smolts in fresh water or seawater, with or without a stressor (PRJNA816922; 35 runs).**
- **Library.** 3'-end library, counted without a length offset (D-015).
- **Seawater vs fresh water, unstressed.** 1,171 DEGs (704 up). mTORC1 signalling and
  oxidative phosphorylation are higher in seawater. Interferon-α and interferon-γ responses
  are lower.
- **Acute stressor.** 2,630 DEGs in fresh water and 2,117 in seawater. In fresh water the
  TNF-α/NF-κB, IL-6/JAK/STAT3 and p53 pathways are up.
- **Replication.** None: the publication link is unconfirmed ([VERIFY]) and no published
  counts were compared.

**Norway: seawater challenge after a short-day-then-continuous-light regime (E-MTAB-8276;
35 runs).**
- **Seawater vs fresh water (days 68, 89 and 110, additive model).** 4,840 DEGs, mostly small
  changes (177 with |log2FC| > 1). Hypoxia, mTORC1 and angiogenesis pathways are up.
  Interferon-α/γ responses and allograft rejection are down.
- **Time.** Day 110 vs day 68 gives 12,990 DEGs. Day explains 80% of the variance of PC1, so
  time since the return to continuous light is the dominant source of variation in this
  design.
- **Genetic structure.** Several loci are on or off between fish on every day, consistent
  with presence/absence variation. Three day 110 freshwater fish that share one genotype
  form their own PC2 cluster and are kept.

**Scotland: three farms × gross gill score (E-MTAB-8855; 44 fish).**
- **Site dominates.** Site explains 69% of the variance of PC1. Site C vs A gives 9,926 DEGs,
  C vs B 2,947 and B vs A 2,770. Immune pathways are lower at sites B and C (Shetland) than at
  site A (Isle of Mull): IL-6/JAK/STAT3, interferon-γ response, complement and allograft
  rejection. Site is a composite of farm, freshwater hatchery, sampling date and water
  temperature (Król et al. 2020), so these are farm effects, not geographic ones.
- **Gill score.** PGD3 vs PGD1 gives 2 DEGs. Rank-based enrichment still finds 13 Hallmark
  pathways, with MYC targets, epithelial–mesenchymal transition and oxidative
  phosphorylation higher in PGD3 gills. This is a coordinated but small shift.
- **Replication of Król et al. (2020) at their threshold (padj < 0.01, |log2FC| > 1).**

  | Contrast | This project | Published |
  |---|---|---|
  | C vs A | 719 | 1,360 |
  | C vs B | 288 | 708 |
  | B vs A | 117 | 240 |
  | PGD3 vs PGD1 | 0 | 0 |

  The order is the same, at about half the number. The paper counted transcripts, used edgeR
  and full-depth reads with 43 samples. This project counts genes from 6 M spots with 44
  samples. Without S44 (sensitivity analysis, D-016): *(pending)*.
- **Outlier.** S44 (site C) is the PCA outlier, with blood and antimicrobial transcripts
  raised. It is probably the unnamed site C library that the authors removed. It is kept in
  the main analysis (D-016).

**Chile: complex gill disease at a sea-cage farm (PRJNA1244153 / GSE293344; 9 libraries, 3
per group).**
- **Damaged tissue.** Damaged gill tissue gives 1,116 DEGs against healthy fish and 981
  against non-damaged tissue of the same affected fish. Non-damaged tissue against healthy
  fish gives only 13. Group explains 95% of the variance of PC1. In damaged tissue, MYC and
  E2F targets, G2M checkpoint, epithelial–mesenchymal transition and coagulation pathways
  are up: a proliferation and tissue-remodelling signal.
- **Published markers.** The study summary (seen only through search summaries of the GEO
  record [VERIFY]) names mmp9, ccl19 and il8 as up in damaged tissue. Here, mmp9 (log2FC 3.2)
  and ccl19a.1 (log2FC 2.4) are up, both padj < 1e-10. The il8 genes are below 13 TPM and are
  removed by the count pre-filter, so they are not tested.
- **Library.** 34–65% of reads fall on rRNA, so about 4–5 M reads per run remain for genes.
  With three fish per group, absent effects are not evidence of no effect.

**Scotland [VERIFY]: freshwater RAS or open-loch rearing, then poly I:C two weeks after
seawater transfer (PRJNA852873; 24 fish).**
- **Poly I:C dominates.** Stimulation explains 85% of the variance of PC1. It gives 3,476 DEGs
  in RAS-reared and 3,988 in loch-reared fish. Interferon-α/γ, TNF-α/NF-κB, IL-6/JAK/STAT3
  and inflammatory-response pathways are up in both.
- **Rearing history.** Rearing explains 78% of PC2. Unstimulated loch fish have higher
  interferon-γ and interferon-α responses, IL-6/JAK/STAT3 signalling and complement than
  unstimulated RAS fish (NES 2.4–3.2; 1,607 DEGs). This matches the paper's highlight that
  loch-reared fish have higher steady-state immune gene expression (Lorgen-Ritchie et al.
  2024; highlights seen through search summaries, full text not accessible).
- **A25.** The authors excluded A25 (RAS poly I:C). In this PCA it lies between controls and
  stimulated fish. Without it, the RAS response grows to 4,207 DEGs, slightly above the loch
  response (4,106). This is in line with the paper's highlight that RAS fish mount a greater
  response (D-012).
- **Sex.** All six RAS controls are male. Adjusting for sex lowers the rearing contrast to
  1,212 DEGs but leaves its immune pathways unchanged (D-017).

**Australia: AGD lesions (GSE166760).** *(pending)*

**Known seawater biology is recovered in both regions** (`results/synthesis/theme_marker_genes.tsv`).
- **Na+/K+-ATPase α1.** All six paralogues change in the same direction in the two seawater
  contrasts: four rise and two fall. The change is significant for all six in the Norwegian
  set and for three in the US set. This fits the known isoforms of the catalytic α-subunit,
  α1a in freshwater and α1b in seawater mitochondria-rich cells (Iversen et al. 2020). The
  RefSeq annotation does not label the paralogues a or b.
- **CFTR II and NKCC1.** CFTR II rises (log2FC 0.75 in the USA set, 1.11 in the Norwegian
  set), as does NKCC1 (`slc12a2`; 0.54 and 0.60).
- **Status of this check.** The marker list was added after the within-study results were
  seen, so this is a positive control, not a pre-specified test.

### 3.5 Is a regional effect estimable?

Every reprocessed dataset comes from a single region. On the 188-sample design matrix,
adding region indicators to study indicators leaves the rank unchanged (7 and 7), so **no
regional effect can be separated from study** (`results/synthesis/region_study_aliasing.json`).
This is a property of the public record, not of the analysis. It also holds across all 22
eligible datasets: none is documented as sampling more than one region.

*(pending: merged PCA variance partition, Figure 10)*

### 3.6 Like-for-like comparisons across regions (descriptive)

*(pending: `results/synthesis/theme_pairs.tsv`, `hallmark_contrast_concordance.tsv`,
Figures 8–9)*

### 3.7 Sensitivity analyses

*(pending: `results/qc/subsampling_sensitivity/`, PRJNA852873 without A25, mean-collapse,
E-MTAB-8276 by day)*

## 4. Discussion

*(pending: interpretation of 3.3–3.7)*

### 4.1 What would make a regional comparison possible

The public data cannot answer "do gill responses differ between regions?" because no
design varies region while holding the rest constant. A study that could answer it would
need:

1. **Several sites per region, sampled within one study** (site nested in region). A region
   effect must be tested against site-to-site variation, not fish-to-fish variation.
   Otherwise the fish are pseudo-replicates of their site.
2. **A common stock or a common-garden design.** Siblings from one egg batch, distributed to
   sites in each region (as E-MTAB-8855 did within Scotland), separate the environment from
   genetics. Reciprocal transplants separate the two further.
3. **Matched timing and life stage.** Sample at the same days since seawater transfer and in
   the same season, or record temperature and salinity so they can be modelled. In
   E-MTAB-8855, site was confounded with a 5.7–13.9 °C range of water temperatures.
4. **One protocol and randomised processing.** Use the same gill sample type (for example the
   second left arch, mid-filament). Extract RNA, prepare libraries and sequence in batches
   that are balanced across sites, so batch is not aliased with region.
5. **Machine-readable metadata at submission**, in the SRA/ENA sample attributes. Record:
   `geo_loc_name` with site, rearing system, stock and its origin, life stage, days since
   transfer, water temperature and salinity, disease score, and sampling date. Of the 38
   projects found here, 21 had no usable geographic information at all.

### 4.2 What the existing data can still support

*(pending)*

## 5. Limitations

See `docs/methods_and_limitations.md` §10. The main ones:
- Region is aliased with study.
- Geographic evidence is weak.
- Contrasts are only partly matched.
- Reads were capped at 6 M spots.
- The reference has no genome decoys.
- Orthology-based enrichment misses teleost-specific genes.
- GEO, ENA and ArrayExpress records could not be verified from this environment
  ([VERIFY] items in `HANDOFF.md`).

## 6. Conclusions

*(pending)*

## Data, code and AI-use statement

- **Data.** All data are public (SRA/ENA/GEO). Accessions are listed in
  `data/curated/dataset_catalogue.tsv`.
- **Code and record.** Code, configuration, environment locks and the full decision record
  are in this repository (branch `claude/ecstatic-keller-90rc1m`).
- **AI use.** The analysis, curation and writing were done by an AI assistant (Claude Code)
  working autonomously. Every curated judgement is recorded with its evidence. Items that
  still need a human check are marked [VERIFY].

## References

The verified references are listed in `docs/literature_review.md` (✓ = DOI matched to the
PMC record). Those cited here: Król et al. 2020; Talbot et al. 2021; Botwright et al. 2021;
Iversen et al. 2020, 2021; Leek et al. 2010; Nygaard et al. 2016; Love et al. 2014 (DESeq2);
Patro et al. 2017 (Salmon); Korotkevich et al. (fgsea) †; Lorgen-Ritchie et al. 2024 †.
