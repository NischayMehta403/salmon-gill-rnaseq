# Comparative feasibility analysis of public Atlantic salmon gill RNA-seq datasets across aquaculture regions

*Draft for internal review, 2026-10-28; records updated 2026-11-15. AI-assisted (Claude Code;
DECISIONS.md D-007). Not peer reviewed, not submitted. Every number below comes from a committed
table under `results/`.*

> **Phase-2 update.** The repository records behind this report were checked against GEO,
> ArrayExpress, PubMed and the papers on 2026-11-13 (D-027). Every sample label used here
> matches its record, so no phase-1 number changes. Statements that relied on unverified
> sources are updated below. Genotypes from the reads (D-028) add three facts: the AGD and
> seawater theme pairs also compare the two continental lineages of Atlantic salmon; two
> GSE179972 controls are one fish, with a small effect on its contrasts; and the four
> excluded liver-profile runs come from 4 dpi fish. The follow-up analyses (genetic
> provenance, duplicated genes, a lesion signature, variance components and power) are
> reported in `docs/phase2_report.md`.

## Abstract

Public RNA-seq data are an obvious way to ask whether Atlantic salmon gill biology differs
between aquaculture regions. We inventoried every *Salmo salar* gill RNA-seq project in the
NCBI SRA metadata snapshot of 2026-10-27: 38 BioProjects, 4,942 runs. We scored them with a
transparent rubric, and reprocessed seven datasets from six regions (188 runs) through one
tested pipeline. An eighth dataset, from Canada (48 runs), was added afterwards as an
exploratory extension.

Two problems that the metadata did not show came to light:
- four GSE179972 runs labelled as 7-day gill samples are liver transcriptomes;
- one dataset is a 3'-end library.

With these handled, the pipeline reproduced published results where they were comparable
(4 dpi in GSE179972: 5,159 vs 4,838 DEGs). It also recovered the seawater switch in gill
ionocyte genes in two regions.

A regional effect was not estimable. Each dataset comes from a single region (design rank 8
with or without region, 200 samples). Study explained 84–98% of the variance of each of the
first five principal components of the merged data, and the 3'-end library alone defined the
first.

Three cross-region theme pairs were fixed before the results were seen. They gave mixed
answers:
- **Gill damage (Scotland and Chile): agreement.** Hallmark NES Spearman ρ = 0.54, 7th of 248
  cross-study pairs.
- **Seawater exposure (USA and Norway): moderate agreement that depends on sampling day.**
  ρ = 0.34, or 0.06–0.67 for single days.
- **Amoebic gill disease (Ireland and Australia): strong disagreement.** ρ = −0.77, with all
  19 jointly significant pathways in opposite directions. The pattern is consistent with
  design differences: a whole-arch time course against day-0 controls, and lesion biopsies
  against naive fish.

In the exploratory Canadian dataset, seawater fish lacked the ionocyte gene switch. The only
pathway shifts shared by all three seawater datasets were lower interferon and
allograft-rejection signatures and higher mTORC1 signalling in seawater.

The public record supports within-study analyses and descriptive cross-study comparisons. It
does not support regional inference. We describe a study design that would.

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
`docs/data_access_and_provenance.md`. Every analysis choice and deviation is recorded in
`DECISIONS.md`.

- **Discovery.** Every *S. salar* run in the NCBI SRA metadata snapshot of 2026-10-27 was
  scanned (45.0 million runs). A sample counted as gill only when a tissue-describing field
  said so.
- **Screening.**
  - Six pass/fail gates and eleven scored criteria.
  - A geographic-evidence scale that never uses the submitter's institution or the
    sequencing centre.
  - Ordered rules that assign each dataset a comparability class (`config/screening_rubric.yaml`).
- **Reprocessing.**
  - Seven datasets (188 runs, six regions) went through one Snakemake workflow: first 6 M
    spots per run, fastp, then Salmon against 96,661 RefSeq *S. salar* transcripts.
  - An eighth dataset (Canada, 48 runs) went through the same workflow later. Its
    cross-study comparisons are exploratory (D-019).
  - Genes were summarised with tximport, and DESeq2 tested each study's own design (apeglm
    shrinkage, BH adjustment).
  - Enrichment used fgsea on MSigDB Hallmark, GO:BP and Reactome via DIAMOND human
    orthologues.
- **Sample and library checks.**
  - Every run was scored with a priori liver and gill marker panels (D-013).
  - One run per dataset was mapped with read positions recorded, to class the library as
    full-length or 3'-end and to record strandedness (D-015).
- **Replication.** DEG counts were recomputed at the authors' thresholds and compared with
  Król et al. 2020 and Talbot et al. 2021.
- **Cross-study.**
  - A sample-level rank check tested whether region is estimable given study.
  - Hallmark NES values were compared for three cross-region theme pairs fixed in advance
    (D-011). Each pair was ranked against all cross-study pairs of contrasts.
  - A merged PCA measured how much variance study and condition explain.
- **Sensitivity.**
  - Four analyses fixed in advance: depth, an outlier the authors excluded, ohnologue
    collapse, and day-specific contrasts (D-012).
  - Five more, added after the results were seen and reported as such: the GSE179972 run
    exclusion (D-013), a library-specific count model (D-015), an outlier (D-016), sex
    adjustment (D-017) and a paired design (D-018).
  - Variants of each theme pair.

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
(Tasmanian stock), the USA and Chile.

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

All 236 runs were quantified: 188 for the seven main datasets and 48 for the Canadian
extension. No run failed the read-level QC flags (Figure 5; `results/tables/dataset_summary.tsv`).

| Dataset (region) | Runs analysed | Layout | Library | Reads after fastp (median, M) | Mapped (median) | rRNA reads (median) |
|---|---|---|---|---|---|---|
| E-MTAB-8855 (Scotland) | 44 of 44 | paired 2 × 50 | stranded, full-length | 11.9 | 86.8% | 1.1% |
| PRJNA1244153 (Chile) | 9 of 9 | paired | stranded, full-length | 11.9 | 69.6% | 44.9% |
| GSE179972 (Ireland) | 26 of 30 | paired 2 × 150 | unstranded, full-length | 11.9 | 90.4% | 0.5% |
| GSE166760 (Australia) | 11 of 11 | paired 2 × 150 | stranded, full-length | 11.6 | 85.0% | 1.7% |
| PRJNA816922 (USA) | 35 of 35 | single 101 | sense-stranded, **3'-end** | 4.1 | 72.3% | 14.8% |
| E-MTAB-8276 (Norway) | 35 of 35 | single 101 | stranded, full-length | 6.0 | 82.1% | 2.0% |
| PRJNA852873 (Scotland [VERIFY]) | 24 of 24 | paired 2 × 150 | unstranded, full-length | 11.9 | 87.1% | 0.9% |
| PRJNA1116796 (Canada; exploratory) | 16 of 48 (vehicle samples; all 48 in the peptide analysis) | paired 2 × 101 | stranded, full-length | 11.9 | 87.2% | 1.1% |

Three findings came from these checks, not from the metadata:

- **Four GSE179972 runs are liver, not gill** (D-013). Runs SRR15110223–SRR15110226,
  labelled 7 dpi gill, take 13–18% of their transcripts from hepatocyte plasma-protein genes:
  albumin, apolipoproteins, fibrinogens, transferrin and hemopexin. Gill ionocyte transporters
  are 15–30 TPM, against 1,671–4,555 TPM in the other runs
  (`results/qc/GSE179972/tissue_identity.tsv`; Figure 5, right).
  - These runs match, by exact read count, the libraries labelled 7 dpi F2–F5 in the paper's
    Table S1.
  - The paper reports that "four of the six AGD-affected samples at 7 dpi clustered together"
    on a PC1 that explained 70% of the variance (Talbot et al. 2021).
  - They were excluded. No other run in any dataset was flagged.
- **PRJNA816922 is a 3'-end library** (D-015). Read starts pile up at the 3' end of
  transcripts: 60% fall in the last 500 nt, against 9–20% in the other seven datasets
  (`results/qc/position_bias.tsv`). Its genes are counted without tximport's length offset.
  The choice changes little (DEG Jaccard 0.96–0.98) but is the correct model.
- **Library composition varies widely.**
  - rRNA takes 34–65% of reads in the Chilean dataset, against 0.5–2% in six others, so its
    effective depth is lower.
  - Strandedness also differs between studies.

**Depth.** On one run with 23.5 M fragments, the 6 M-spot cap agrees with full depth at
log-CPM r = 0.991 (0.995 in the top expression quartile, 0.74 in the bottom one). It loses
20% of the genes with at least 10 reads (`results/qc/subsampling_sensitivity/`).

### 3.4 Within-study results and replication of published findings

DEG counts are at padj < 0.05 with no fold-change cut-off, unless stated otherwise
(`results/de/*/de_summary.tsv`; Figure 7). Within-study PCA is in Figure 6. Per-dataset
reports, with top genes, top pathways and curator notes, are in `results/reports/`.

**Ireland: AGD challenge (GSE179972; 26 of 30 runs).**
- **Replication of Talbot et al. (2021) at their threshold.** 4 dpi vs 0 dpi gives 5,159 DEGs
  (2,031 up, 3,128 down), against 4,838 published (1,853 up, 2,985 down), a ratio of 1.07
  (`results/tables/replication_checks.tsv`). The share of up-regulated genes is below one half
  at 4, 14 and 16 dpi (0.39, 0.44 and 0.40), as in the paper (0.38, 0.48 and 0.45).
- **7 dpi.** With the two remaining fish, 7 dpi gives 282 DEGs, 38% of them up. With all 30
  runs (sensitivity analysis), 7 dpi gives 9,572 DEGs, 53% up. This is close to the paper's
  pattern (59.6% up; 9,469 genes significant only at 7 dpi). The four liver runs also inflate
  the dispersion of every contrast: with them, 4 dpi falls to 1,728 DEGs.
- **Pathways.** Every time point shows the same direction: oxidative phosphorylation, MYC
  targets, mTORC1 signalling and the unfolded protein response are lower than at 0 dpi, and
  myogenesis is higher. This already holds at 4 dpi, before lesions are visible. Only 0 dpi
  fish were sequenced as controls, so these shifts combine infection with time in the trial.

**Australia: AGD lesions (GSE166760; 11 biopsies).**
- **Lesions.** Lesion vs naive gives 8,488 DEGs, distal (non-lesion) tissue vs naive 3,463, and
  lesion vs distal 2,117. In both lesion and distal tissue, MYC and E2F targets, mTORC1
  signalling and the unfolded protein response are up, and epithelial–mesenchymal transition,
  myogenesis and TGF-β signalling are down. This is a proliferation signal that extends beyond
  the lesion.
- **Pairing.** Lesion and distal biopsies come from the same three fish. A within-fish paired
  analysis gives the same pathway picture (Hallmark NES ρ = 0.90; D-018).
- **Composition.** Lesion libraries have a lower gill marker panel (374–953 TPM, against
  2,456–3,164 TPM in naive fish), which points to a different cell composition.

**USA: smolts in fresh water or seawater, with or without a stressor (PRJNA816922; 35 runs).**
- **Seawater vs fresh water, unstressed.** 1,171 DEGs (704 up). mTORC1 signalling and
  oxidative phosphorylation are higher in seawater. Interferon-α and interferon-γ responses
  are lower.
- **Acute stressor.** 2,630 DEGs in fresh water and 2,117 in seawater. In fresh water the
  TNF-α/NF-κB, IL-6/JAK/STAT3 and p53 pathways are up.
- **Replication.** None. The publication (Monette & Velotta 2022) was identified in phase 2,
  but its full text could not be reached, so no published counts were compared. Its abstract
  confirms that the seawater exposure was a 24 h tolerance test.

**Norway: seawater challenge after a short-day-then-continuous-light regime (E-MTAB-8276;
35 runs).**
- **Seawater vs fresh water (days 68, 89 and 110, additive model).** 4,840 DEGs, mostly small
  changes (177 with |log2FC| > 1). Hypoxia, mTORC1 and angiogenesis pathways are up.
  Interferon-α/γ responses and allograft rejection are down.
- **By day.** The seawater response is strongest on day 68 (4,084 DEGs) and much weaker on
  days 89 and 110 (838 and 702). Iversen et al. (2021) report the same.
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

  | Contrast | This project | Without S44 | Published |
  |---|---|---|---|
  | C vs A | 719 | 811 | 1,360 |
  | C vs B | 288 | 359 | 708 |
  | B vs A | 117 | 129 | 240 |
  | PGD3 vs PGD1 | 0 | 0 | 0 |

  The order is the same, at about half the number. The paper counted transcripts, used edgeR
  and full-depth reads with 43 samples. This project counts genes from 6 M spots with 44
  samples.
- **Outlier.** S44 (site C) is the PCA outlier, with blood and antimicrobial transcripts
  raised. It is probably the unnamed site C library that the authors removed. It is kept in
  the main analysis, and removing it moves the counts towards the published ones (D-016).

**Chile: complex gill disease at a sea-cage farm (PRJNA1244153 / GSE293344; 9 libraries, 3
per group).**
- **Damaged tissue.** Damaged gill tissue gives 1,116 DEGs against healthy fish and 981
  against non-damaged tissue of the same affected fish. Non-damaged tissue against healthy
  fish gives only 13. Group explains 95% of the variance of PC1. In damaged tissue, MYC and
  E2F targets, G2M checkpoint, epithelial–mesenchymal transition and coagulation pathways
  are up: a proliferation and tissue-remodelling signal.
- **Published markers.** The GEO series summary (Vidal et al. 2025) names mmp9, ccl19 and il8
  as key genes of damaged tissue. Here, mmp9 (log2FC 3.2)
  and ccl19a.1 (log2FC 2.4) are up, both padj < 1e-10. The il8 genes are below 13 TPM and are
  removed by the count pre-filter, so they are not tested.
- **Power.** With three fish per group and about 4–5 M non-rRNA reads per run, absent effects
  are not evidence of no effect.

**Scotland: freshwater RAS or open-loch rearing, then poly I:C two weeks after seawater
transfer (PRJNA852873; 24 fish; region confirmed in phase 2, D-027).**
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

**Canada: juveniles in fresh water or seawater, gill samples treated ex vivo (PRJNA1116796;
exploratory, D-019; 16 fish).**
- **Seawater vs fresh water (vehicle samples, 8 vs 8 fish).** 1,856 DEGs (736 up). Oxidative
  phosphorylation, fatty-acid metabolism, MYC targets and mTORC1 signalling are higher in
  seawater. TNF-α/NF-κB, epithelial–mesenchymal transition, coagulation, angiogenesis and the
  interferon responses are lower.
- **Peptides.** Urocortin-3 and CRF-a, compared with vehicle within the same fish (16 pairs),
  change no gene at padj < 0.05.
- **Context.** The study is published (Culbert et al. 2025, identified in phase 2). Every
  sample is a gill filament explant cultured for 24 h in the same medium before RNA
  extraction, so the seawater contrast compares explants of seawater- and freshwater-acclimated
  fish, not gills taken straight from the fish.

**Known seawater biology is recovered in the USA and Norway, but not in the Canadian
explants** (`results/synthesis/theme_marker_genes.tsv`).
- **Na+/K+-ATPase α1.** All six paralogues change in the same direction in the two seawater
  contrasts: four rise and two fall. The change is significant for all six in the Norwegian
  set and for three in the US set. This fits the known isoforms of the catalytic α-subunit,
  α1a in freshwater and α1b in seawater mitochondria-rich cells (Iversen et al. 2020). The
  RefSeq annotation does not label the paralogues a or b.
- **CFTR II and NKCC1.** CFTR II rises (log2FC 0.75 in the USA set, 1.11 in the Norwegian
  set), as does NKCC1 (`slc12a2`; 0.54 and 0.60).
- **Canada.** None of these genes changes in the Canadian seawater contrast (all padj > 0.09).
  The two α1 paralogues that fall in seawater in the USA and Norway rise slightly. The
  Canadian "seawater" gills therefore lack the ionocyte switch. Possible reasons include a
  short exposure, a juvenile stage not yet capable of the switch, and the ex vivo incubation.
  This study cannot tell them apart.
- **Status of this check.** The marker list was added after the within-study results were
  seen, so this is a positive control, not a pre-specified test.

### 3.5 Is a regional effect estimable?

**No.** Every reprocessed dataset comes from a single region. On the design matrix of the
200 analysed samples (eight datasets, seven regions), adding region indicators to study
indicators leaves the rank unchanged (8 and 8), so no regional effect can be separated from
study
(`results/synthesis/region_study_aliasing.json`). This is a property of the public record,
not of the analysis. It also holds across all 22 eligible datasets: none is documented as
sampling more than one region.

**Study dominates the merged data.** Counts from all eight datasets were merged on 22,351
shared genes and analysed with PCA (Figure 10; `results/synthesis/merged_pca_variance_partition.tsv`).

| Merged PC | Variance | Explained by study | Added by condition within study |
|---|---|---|---|
| PC1 | 29% | 98% | 1% |
| PC2 | 13% | 94% | 4% |
| PC3 | 10% | 84% | 5% |
| PC4 | 6% | 94% | 4% |
| PC5 | 5% | 91% | 7% |

The largest axis separates the one 3'-end library (PRJNA816922) from all other samples. The
second separates the Canadian explant libraries. The leading structure of the
pooled public data is therefore library protocol and study, not biology. This is why counts
are not pooled across studies and no batch correction is applied (Nygaard et al. 2016).

### 3.6 Like-for-like comparisons across regions (descriptive)

Hallmark NES values were compared for the three theme pairs fixed in advance (D-011;
`results/synthesis/theme_pairs.tsv`; Figure 9). Pathway NES values are not independent, so
each pair is placed among all 248 cross-study pairs of the 24 main contrasts, including the
Canadian one. The background is centred on zero: median ρ = −0.05, interquartile range −0.33
to 0.21
(`hallmark_contrast_concordance.tsv`; Figure 8).

| Theme | Contrasts | ρ (NES) | Rank of 248 | Significant in both: same / opposite |
|---|---|---|---|---|
| Gill damage | Scotland PGD3 vs PGD1 ↔ Chile damaged vs healthy | 0.54 | 7 | 9 / 2 |
| Seawater | USA SW vs FW ↔ Norway SW vs FW | 0.34 | 33 | 6 / 0 |
| AGD | Ireland 16 vs 0 dpi ↔ Australia lesion vs naive | −0.77 | 243 | 0 / 19 |

- **Gill damage.** The Scottish and Chilean contrasts share a proliferation and remodelling
  signal: MYC and E2F targets, epithelial–mesenchymal transition, coagulation, oxidative
  phosphorylation and DNA repair, all higher in damaged gills. The agreement holds with
  ohnologue mean-collapse (ρ = 0.52), but weakens without the Scottish outlier S44 (ρ = 0.39,
  3 pathways significant in both; `results/synthesis/theme_pair_robustness.tsv`).
- **Seawater.** Both regions show lower interferon-α and interferon-γ responses and
  allograft rejection, and higher mTORC1 signalling, in seawater. Agreement depends strongly
  on the Norwegian sampling day: ρ = 0.06 on day 68, 0.67 on day 89 and 0.18 on day 110. The
  two designs are only partly matched: a 24 h challenge in Norway, and an unrecorded exposure
  in the USA.
- **AGD.** The two AGD datasets disagree. All 19 pathways significant in both go in opposite
  directions: MYC/E2F targets, mTORC1, oxidative phosphorylation and the unfolded protein
  response are down in Ireland and up in Australia. The disagreement is robust:
  - ρ = −0.79 with Irish 4 dpi, before lesions are visible;
  - ρ = −0.84 with Australian distal, non-lesion tissue;
  - ρ = −0.86 with mean-collapse;
  - ρ = −0.79 with all 30 Irish runs.

  The two designs differ in ways that could each produce it. Ireland is a whole-arch time
  course against day-0 controls only, so time in the trial is confounded with infection.
  Australia is a set of lesion and distal biopsies from established infections against naive
  fish. Geography cannot be separated from either design.

**Exploratory: a third seawater dataset (Canada; D-019).**
- **USA vs Canada.** The Canadian seawater contrast agrees moderately with the USA one:
  ρ = 0.33, rank 34 of 248, 12 of 14 jointly significant pathways in the same direction.
- **Norway vs Canada.** It disagrees with the Norwegian one: ρ = −0.30, rank 178, 4 same and
  7 opposite.
- **Common to all three.** Lower interferon-α and interferon-γ responses and allograft
  rejection, and higher mTORC1 signalling, in seawater. These are the only shifts shared by
  all three seawater datasets.
- **Ionocyte genes.** The switch in these genes, seen in the USA and Norway, is absent in
  Canada (§3.4). So a "seawater vs fresh water" label does not guarantee a comparable
  physiological state across studies.

### 3.7 Sensitivity analyses

| Analysis | Result | Record |
|---|---|---|
| Depth (6 M spots vs full depth, one run) | log-CPM r = 0.991; 20% of genes with ≥ 10 reads lost | D-012 |
| Ohnologue mean-collapse instead of max-\|stat\| | Hallmark NES ρ 0.89–0.98 over 24 contrasts (median 0.96) | D-012 |
| PRJNA852873 without A25 | RAS poly I:C response 3,476 → 4,207 DEGs | D-012 |
| E-MTAB-8276 by day | seawater DEGs 4,084 / 838 / 702 on days 68 / 89 / 110 | D-012 |
| GSE179972 with all 30 runs | 7 dpi 282 → 9,572 DEGs; 4 dpi 5,159 → 1,728 | D-013 |
| PRJNA816922 without length offset | DEG Jaccard 0.96–0.98; Hallmark NES ρ ≥ 0.996 | D-015 |
| E-MTAB-8855 without S44 | site DEGs move towards the published counts | D-016 |
| PRJNA852873 with sex | rearing contrast 1,607 → 1,212 DEGs; immune pathways unchanged | D-017 |
| GSE166760 paired within fish | lesion vs distal 2,117 → 1,024 DEGs; Hallmark NES ρ = 0.90 | D-018 |

The within-study conclusions do not depend on these choices. Among the cross-study
conclusions, the AGD disagreement is robust. The size of the other two agreements depends on
analysis choices: the Scottish outlier for the gill-damage pair, and the sampling day for
the seawater pair.

## 4. Discussion

**The public record answers within-study questions well.** Uniform reprocessing reproduced
published DEG counts where the designs allowed it (Talbot et al. 2021 at 4 dpi: ratio 1.07).
Where it did not match exactly, it reproduced their order and direction (Król et al. 2020).
It also recovered textbook seawater biology in two regions, and the findings that the
PRJNA852873 and GSE293344 authors highlight. Reprocessing from raw reads is therefore
feasible and reliable at 6 M spots per run.

**Uniform reprocessing also finds problems that metadata hide.**
- In GSE179972, four "gill" libraries are liver. They are probably the source of that study's
  distinctive 7 dpi result.
- One library is 3'-end, and that protocol alone dominates the merged data.

Neither problem is visible in the SRA records. Both are cheap to detect with the tissue and
library checks described here, which should precede any reuse of public data.

**Regional inference is not possible with these data.** Every study samples one region, so
region is aliased with study. Study, laboratory, stock, life stage, disease model, sampling
design and library protocol all move together with region. The merged PCA shows the
consequence: study explains 82–98% of the variance of every leading component, and the first
is a library protocol. No batch correction can separate region from study when the two are
the same (Nygaard et al. 2016).

**Descriptive comparisons are informative, but mostly about design.**
- **Gill damage.** The best-matched pair, damaged vs less damaged gills in Scotland and
  Chile, shares a proliferation and remodelling programme. This looks like a general gill
  damage response. Australian AGD lesions show it too.
- **Seawater.** The seawater pair agrees on the ionocyte genes but only moderately at the
  pathway level, and that agreement depends on the sampling day.
- **AGD.** Two studies of the same disease disagree completely. The Irish signal appears
  before lesions and at every time point, which suggests that the day-0-only control design,
  not the disease, drives much of it.
- **Canada.** In the exploratory Canadian dataset, "seawater" gills lack the ionocyte switch
  that defines seawater acclimation in the other two. A shared label is not a shared
  physiological state. Exposure time, life stage and sample handling need to be recorded
  before contrasts can be called matched.

A naive cross-study analysis would have read the AGD disagreement as a regional difference
in AGD biology between Ireland and Australia. The evidence here does not support that
reading.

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
   E-MTAB-8855, site was confounded with a 5.7–13.9 °C range of water temperatures. In
   E-MTAB-8276, the seawater response changed several-fold between sampling days.
4. **Time-matched controls.** Every infected or treated time point needs its own controls.
   GSE179972 shows how a day-0-only control design can dominate a time course.
5. **One protocol and randomised processing.** Use the same gill sample type (for example the
   second left arch, mid-filament) and one library protocol. Extract RNA, prepare libraries
   and sequence in batches that are balanced across sites, so batch is not aliased with
   region.
6. **Sample identity checks before submission.** Run marker-panel checks like the one here
   (D-013).
7. **Machine-readable metadata at submission**, in the SRA/ENA sample attributes. Record:
   `geo_loc_name` with site, rearing system, stock and its origin, life stage, days since
   transfer, water temperature and salinity, disease score, sex, and sampling date. Of the
   38 projects found here, 21 had no usable geographic information at all.

### 4.2 What the existing data can still support

- **Within-study reanalysis** of any of the 22 eligible datasets, with the checks and the
  pipeline here. Eight are done. The costs of the others are in
  `docs/compute_requirements.md`.
- **Gene- and pathway-level descriptions** of conserved gill responses that recur across
  independent studies, such as the gill damage programme or the seawater ionocyte switch.
  These must be framed as consistency across studies, not as regional effects.
- **Hypotheses for a designed study.** For example, whether the rearing-history effect on
  baseline immune state (PRJNA852873) is general, or whether the gill damage programme is
  shared between AGD and complex gill disease. These need the designs listed in §4.1.
- **Data-quality screening** of public salmon data, as in D-013 and D-015, which is useful
  for any future meta-analysis.

## 5. Limitations

See `docs/methods_and_limitations.md` §10. The main ones:
- **Region is aliased with study** in every dataset.
- **Geographic evidence is weak for most public data** (21 of 38 projects have none). For
  the reprocessed datasets it was confirmed in phase 2 (D-027).
- **Theme pairs are only partly matched** by stage, timing, tissue sample and protocol.
- **Reads were capped at 6 M spots.**
- **The reference has no genome decoys.**
- **Orthology-based enrichment misses teleost-specific genes**, and Hallmark sets describe
  gill cell types poorly.
- **Several analyses were added after results were seen** (D-013 and D-015 to D-018, the
  marker genes and the theme-pair variants), and so was the Canadian dataset (D-019). They
  are labelled as such and are not confirmatory.
- **Records were verified only in phase 2.** The phase-1 analyses were run from SRA
  attributes and published tables. The GEO, ArrayExpress and PubMed records checked on
  2026-11-13 confirmed every label (D-027).
- **The analysis is AI-curated** and has not been double-checked by a person.

## 6. Conclusions

1. **Data found.** Public *S. salar* gill RNA-seq data are plentiful: 38 projects and 4,942
   runs. But most records lack the geographic and design metadata needed for cross-region
   use.
2. **Reprocessing works.** Uniform reprocessing of seven datasets, and one exploratory
   extension, reproduced published within-study results and known seawater biology. It also
   uncovered a tissue swap and a protocol difference that the metadata did not show.
3. **No regional effect.** A regional effect is not estimable from the public record:
   region is aliased with study, and study and protocol dominate the merged data.
4. **Design, not geography.** Pre-specified cross-region comparisons were descriptive and
   mixed: agreement for gill damage, day-dependent agreement for seawater exposure, and
   disagreement for AGD that is better explained by design than by geography. A third
   seawater dataset shared only a small core of pathway shifts, without the ionocyte
   response.
5. **New data needed.** Answering the regional question needs a purpose-built,
   multi-region study with sites nested in regions, a common stock, time-matched controls,
   one protocol and complete metadata (§4.1).

## Data, code and AI-use statement

- **Data.** All data are public (SRA/ENA/GEO). Accessions are listed in
  `data/curated/dataset_catalogue.tsv`.
- **Code and record.** Code, configuration, environment locks and the full decision record
  are in this repository (branch `claude/ecstatic-keller-90rc1m`).
- **AI use.** The analysis, curation and writing were done by an AI assistant (Claude Code)
  working autonomously. Every curated judgement is recorded with its evidence. The few items
  that still need a human check are listed in `HANDOFF.md` §3.
- **Data quality.** The GSE179972 tissue-identity finding has not been communicated to the
  authors or to GEO. That is the repository owner's decision (`HANDOFF.md` §4).

## References

Full entries are in `docs/literature_review.md` (literature) and
`docs/methods_and_limitations.md` §11 (software). ✓ = DOI matched to the PMC record. Those
cited here:
- Król et al. 2020;
- Talbot et al. 2021;
- Botwright et al. 2021;
- Iversen et al. 2020, 2021;
- Leek et al. 2010;
- Nygaard et al. 2016;
- Love et al. 2014 (DESeq2);
- Patro et al. 2017 (Salmon);
- Korotkevich et al. (fgsea) †;
- Lorgen-Ritchie et al. 2024 (verified in phase 2 against the University of Aberdeen copy).

† = not verified against a primary record from this environment.
