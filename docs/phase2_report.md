# What public Atlantic salmon gill RNA-seq can still show: verified records and samples, duplicated genes, a tissue-damage programme and the design of a regional study

*Phase-2 report, draft for internal review, 2026-11-22, with the phase-2b additions of
2026-11-27 and 2026-12-03 (§3.7, §3.8). AI-assisted (Claude Code; `DECISIONS.md` D-007). Not
peer reviewed, not submitted. It follows `docs/feasibility_report.md` (phase 1). Every number
below comes from a committed file under `results/` or `data/`. The analyses were specified
in `DECISIONS.md` D-020 to D-026, D-029, D-030 and D-032, and committed (commits `12de167`,
`0905c5a` and `e71fe75`) before any of their results existed. Additions made later are
labelled as such.*

## Abstract

Phase 1 showed that a regional effect on the Atlantic salmon gill transcriptome cannot be
estimated from public RNA-seq data, because every study comes from one region. Phase 2 asks
what the same data can still show. It has five strands.

**Verification.** Repository records were read for the first time. Of 33 claims about them,
33 were confirmed, and 132 of 132 sample labels match GEO or ArrayExpress. Four runs of
GSE179972 that phase 1 identified as liver are liver in the authors' own deposited count
matrix as well: 17–25% of their counts fall in a liver marker panel, against at most 0.02%
in the other 26 samples. The transcript reference of phase 1 was identified as RefSeq
release GCF_965601325.2-RS_2026_09.

**Genotypes from the reads.** Genotypes called from 259 runs place every dataset in one of
the two Atlantic salmon lineages. The Tasmanian fish are North American; the Chilean, Irish,
Norwegian and Scottish fish are European. Nuclear and mitochondrial calls agree in all 252
runs with a mitochondrial clade, and no run is a hybrid. Two of the three phase-1 theme pairs
(AGD, and seawater) therefore compare the two lineages as well as two regions and two
studies. The genotypes also audit the samples. All 51 pairs of runs labelled as one fish are
one fish, and no fish appears in two studies. But two GSE179972 control "fish" are one fish,
and its four liver-profile runs come from four of its 4 dpi fish, with labels shifted by one.
One Chilean fish gave both a damaged and a non-damaged sample. The Norwegian fish are a
sibship. Leaving out a copy of the duplicated control changes the differential expression
within the range seen when another control is left out, and the fold changes do not move.

**A ninth dataset.** A third amoebic gill disease (AGD) study, from Scotland, has a pathway
profile that matches the Australian AGD lesions (Spearman ρ = 0.89, the closest of 24
contrasts). It runs opposite to every time point of the Irish challenge (ρ = −0.55 to −0.77).
This is exploratory, but it suggests that the AGD disagreement of phase 1 comes from the
Irish design rather than from geography.

**Ss4R ohnologues.** The salmonid whole-genome duplication left 10,288 gene pairs that can be
mapped and, in 9,720 cases, quantified separately. The two copies of a pair respond alike
across 24 contrasts (median correlation 0.55, against 0.00 for matched random pairs). Where
they differ, the difference is reproducible between independent studies. For the seawater
pair of studies, the correlation of copy differences is 0.35 (permutation p < 10⁻⁴), the
highest of 248 pairs of studies. Across all 248, copy differences replicate in proportion to
how well the shared response replicates (r = 0.87). Duplicate divergence is therefore a
stable property of the pair, not study noise.

**A damage programme and a regional design.** A lesion signature derived in Australia
replicates in damaged Chilean gills and in more severely affected Scottish fish, and tracks
gill score and amoebic load across 23 fish. It also passes the same test in five of seven
negative controls, so it marks a general state of gill activation rather than lesions.
Variance components put the between-farm variance (mean 0.043 on the log2 scale) at a
seventh of the between-fish variance (0.30), and the between-study variance (0.37) at
8.5 times the between-farm variance. A study of a two-fold regional difference needs four
to five sites per region for half of the genes to reach 80% power. With three or fewer
sites, under 1% of genes do. Treating fish as replicates inflates false positives three- to
34-fold.

**Phase 2b: cell types and one more sample.** In a public single-nucleus atlas of the gill,
the two copies of 47% of 4,640 expressed Ss4R pairs are partitioned among cell types, and the
more alike the copies' cell-type profiles, the more alike their responses in the bulk studies
(partial ρ = 0.24). Duplicate divergence is therefore partly cell-type divergence. Whether
the replicated seawater copy differences come from cell composition could not be tested: 24 h
of seawater does not change the ionocyte share of the atlas fish, and the test's positive
control failed. Deep genotypes show that the unresolved Scottish library F558G holds fish 468's
genome with about 22% of a second fish's RNA (a post hoc reading, after a calibration of the
pre-registered test failed); the second fish is none of the other 21 sequenced fish.


## 1. Introduction

Phase 1 reprocessed eight public gill RNA-seq datasets from seven regions and reached a
negative answer for its main question: region and study are aliased, so no analysis of the
public record can attribute a difference to geography. It also found that the public record
itself needed checking: four runs labelled gill were liver, and one library was a 3'-end
protocol. Phase 1 could not open GEO, ENA or ArrayExpress, so many records stayed unverified.

Phase 2 starts from what remained possible.

1. **Are the records right?** With NCBI and EBI reachable, every claim the project makes
   about a record can be checked against the record itself.
2. **Is region also aliased with lineage?** Atlantic salmon has two deeply diverged lineages,
   European and North American. Farmed stocks are moved between continents, so a fish's
   rearing country does not give its lineage. RNA-seq reads carry genotypes, which can show
   the lineage of every dataset and test whether runs labelled as the same or different fish
   really are.
3. **Do duplicated genes respond alike?** About half of the salmon genome is still present in
   two copies from the salmonid-specific whole-genome duplication, Ss4R (Lien et al. 2016;
   Robertson et al. 2017). Expression divergence between the copies is known from tissue
   atlases (Varadharajan et al. 2018; Gillard et al. 2021) and for single gene families
   (Dalziel et al. 2014; Grimholt et al. 2020). Whether copy-specific *responses* to a
   stimulus are reproducible between independent studies has, as far as our search found,
   not been tested. The public gill data are well suited to the question, because they
   contain independent studies of matched contrasts.
4. **Is there a shared tissue-damage programme?** Phase 1 found agreement between damaged
   gills in Scotland and Chile and disagreement between two AGD studies.
5. **How should a regional study be designed?** Phase 1 recommended sites nested in regions.
   The data can say how many.

Each analysis was specified, with hypotheses and decision rules, before it was run
(D-020 to D-026). The questions were chosen after phase 1, partly because of its results, so
fixing the tests in advance removes analytic flexibility but does not make the analyses
confirmatory of the original brief.

## 2. Methods (summary)

Full specifications are in `DECISIONS.md`. Code paths are given with each item.

- **Record verification (D-021, D-027; `src/sgr/records.py`, `src/sgr/external_checks.py`).**
  - 33 claims about the records, each with the record that should state it
    (`config/record_claims.yaml`), are searched in that record. Sources: GEO series and
    sample records, ArrayExpress SDRF and IDF files, BioProject and PubMed through NCBI
    E-utilities, the Dryad API, PMC open access, and the University of Aberdeen repository.
  - Sample labels are compared one by one with the GEO sample records or the SDRF.
  - The phase-1 tissue panels (D-013) are scored in the count matrix that the authors of
    GSE179972 deposited in GEO.
  - The phase-1 transcripts are compared, by accession, version and MD5, with the official
    transcript files of two RefSeq annotation releases.
- **Ninth dataset (D-022).** PRJNA552604 (Robledo et al. 2020): 23 AGD-infected fish, 11
  resistant and 12 susceptible, with gill score and amoebic load from the paper's
  Additional file 3. Processed exactly as in phase 1, with design `~ condition`. It is kept
  out of the phase-1 synthesis.
- **Genetic provenance and identity (D-023; `workflow/run_genotypes.sh`,
  `src/sgr/genotype.py`).**
  - Reads are aligned with bwa-mem2 (Vasimuddin et al. 2019) to one transcript per gene plus
    the mitochondrial genome NC_001960.1. Only primary alignments with MAPQ ≥ 30 are kept.
  - Per run: 300 Mb of sequence in a discovery panel (the first four runs of each of the
    nine datasets) and 150 Mb elsewhere.
  - Candidate SNPs are called jointly on the panel with bcftools (Danecek et al. 2021), in
    4,275 genes expressed in all eight phase-1 datasets.
  - Genotypes come from allele counts (depth ≥ 8), followed by site filters, a PCA fitted on
    one run per fish, an ancestry index at sites diagnostic between the anchor datasets,
    KING-robust kinship (Manichaikul et al. 2010) and mitochondrial consensus sequences.
  - Added after the primary results (post hoc): each question repeated on the sites
    informative for it; the 51 labelled duplicate pairs as positive controls; and Hudson's
    Fst between datasets (exploratory).
  - Effect of a duplicate on the differential expression (`src/sgr/duplicate_check.py`):
    each fish of the affected group is left out in turn, and the variants that leave out a
    copy of the duplicate are compared with the others.
- **Ss4R ohnologues (D-024; `workflow/run_ohnologues.sh`, `src/sgr/ohnologues.py`).**
  - Map: one protein per gene of the fSalSal1 annotation, DIAMOND all-against-all
    (Buchfink et al. 2021), MCScanX collinear blocks (Wang et al. 2012), and one-to-one
    anchor pairs.
  - Ss4R rule, with northern pike (fEsoLuc1) as the outgroup: both copies share the best
    pike hit, and are more identical to each other than either is to it.
  - Separability: 200 reads per gene were simulated from one copy at a time, in three
    library designs, and quantified with the phase-1 Salmon index. A pair is separable if
    at most 5% of reads go to the other copy in every design.
  - Tests:
    - co-response: correlation of the two copies' Wald statistics across the 24
      contrasts, against 1,000 sets of expression-matched random pairs;
    - reproducibility of copy differences, Δ = log2FC(copy A) − log2FC(copy B), between
      independent studies: Spearman correlation, with p-values from 10,000 permutations
      that swap copy labels within pairs.
- **Lesion signature (D-026; `src/sgr/lesion_signature.py`).**
  - Signature: genes with adjusted p < 0.05 and |shrunken log2FC| ≥ 1 in Australian lesion
    vs distal tissue. 437 genes are up and 480 down.
  - Test: fgsea in 15 target contrasts (three predicted to replicate, five without a
    prediction, seven negative controls).
  - Module score against severity in the 23 Scottish fish.
- **Variance components and power (D-025; `src/sgr/variance_ladder.py`,
  `src/sgr/tank_unit.py`).**
  - Expression: log2 CPM after median-of-ratios size factors.
  - Components, by the method of moments from mean squares:
    - fish: residual variance under each dataset's design;
    - tank: the six tanks of PRJNA852873, nested in rearing origin;
    - site: the three farms of E-MTAB-8855, after the PGD score;
    - study: the variance of baseline-group means across datasets.
  - Power of a t-test on site means for two regions, with site and residual mean squares
    moderated as in limma (Smyth 2004).
  - Both formulas checked by simulation.
- **Phase 2b: cell-type partitioning of ohnologues (D-030; `workflow/run_cell_partition.sh`,
  `src/sgr/cell_partition.py`).** Specified and committed before it was run (commit
  `0905c5a`).
  - Atlas: the eight single-nucleus libraries of GSE166686 (West et al. 2021), two fish at
    each of four states, the last 24 h after transfer to seawater.
  - Genes mapped to fSalSal1 through NCBI GeneID; nuclei clustered with scanpy (Wolf et al.
    2018), Harmony on sample (Korsunsky et al. 2019) and Leiden (Traag et al. 2019);
    ionocyte clusters from the seawater marker genes of D-011.
  - Copy profiles across clusters; their split-half reliability; and copy differences
    predicted from the change in cluster proportions between the fresh-water smolts and the
    seawater fish, set against the bulk copy differences of D-024.
- **Phase 2b: deep genotypes of one pair (D-029; `workflow/run_mixture_check.sh`,
  `src/sgr/mixture.py`).** The first 6 M spots of five runs, and a binomial mixture model of
  the reads of one run at sites where the other is homozygous, calibrated on a duplicate and
  on two different fish.

## 3. Results

### 3.1 The public record, verified

- **Claims.** 33 of 33 claims were confirmed in the record named for them
  (`data/metadata/record_verification/record_claims.tsv`, with the quoted text and URL of
  each). Among them:
  - PRJNA852873 is Scottish: a commercial supplier in Scotland, and seawater tanks at
    Machrihanish (Lorgen-Ritchie et al. 2024).
  - GSE293344 comes from an open sea-cage farm in the Aysén Region, Chile, is BioProject
    PRJNA1244153 and is published (Vidal et al. 2025).
  - The seawater exposure of PRJNA816922 was a 24 h tolerance test (Monette & Velotta 2022),
    the same duration as in Norway.
  - PRJNA1116796 is published (Culbert et al. 2025). Its samples are gill filaments cultured
    for 24 h in one medium.
  - The library that Król et al. 2020 removed as an outlier is fish 95 (ArrayExpress IDF).
    That is sample S44, which the phase-1 sensitivity analysis D-016 removed on PCA
    grounds alone.
- **Labels.** 132 of 132 sample labels are identical to the GEO sample records or the
  ArrayExpress SDRF (`label_checks.tsv`): GSE179972 30/30, GSE166760 11/11 plus the three
  excluded runs, GSE293344 9/9, E-MTAB-8855 44/44, E-MTAB-8276 35/35. No phase-1 analysis
  had to be re-run. Matching the record does not make a label right: the genotypes find two
  label errors in GSE179972 that the record shares (§3.3).
- **The liver runs.** In the authors' own count matrix (featureCounts against the genome,
  deposited in GEO), samples T5_GAGD2 to T5_GAGD5 have 17.4–24.6% of their counts in the
  liver panel and 43–78 counts per million in the gill panel. The other 26 samples have at
  most 0.02% and 4,630–9,709 counts per million
  (`data/metadata/record_verification/GSE179972_author_counts_panels.tsv`). The finding
  therefore does not depend on this project's pipeline or on the SRA upload. All four are
  labelled gill, 7 dpi, in GEO. The genotypes show which fish they come from (§3.3).
- **The reference.** 96,336 of the 96,661 phase-1 transcripts are identical to release
  GCF_965601325.2-RS_2026_09 (assembly fSalSal1), against 5,901 for the Ssal_v3.1 release
  (`data/reference/refseq_release_check.json`). The release's 20,387 other accessions are
  all exact duplicates of extracted sequences, which the BLAST database stores once.
- **Scores.** Five rubric scores rose (`score_changes.tsv`). No dataset changed class.

### 3.2 A ninth dataset: AGD severity in Scotland

PRJNA552604 passed every phase-1 check: no read-QC or tissue flag, and 91.6% of reads
mapped. With 11 resistant against 12 susceptible fish, nine genes reach adjusted p < 0.05,
a count that depends on single fish (§3.3).
Twenty-nine Hallmark pathways do: MYC and E2F targets, mTORC1, G2M checkpoint and oxidative
phosphorylation are higher in susceptible fish, and epithelial–mesenchymal transition and
myogenesis are lower.

*Exploratory (added after this result was seen; D-022).* The Hallmark profile is closest to
the Australian AGD contrasts, of the 24 phase-1 contrasts
(`results/synthesis/exploratory_PRJNA552604_hallmark_concordance.tsv`):

| Contrast | ρ (NES) | Rank of 24 | Significant in both: same / opposite |
|---|---|---|---|
| Australia, lesion vs naive | 0.89 | 1 | 23 / 0 |
| Australia, distal vs naive | 0.88 | 2 | 22 / 0 |
| Canada, seawater vs fresh water (explants) | 0.76 | 3 | 23 / 0 |
| Ireland, 4, 7, 14 and 16 dpi vs 0 dpi | −0.55 to −0.77 | 21–24 | 0–3 / 9–16 |

Phase 1 found that Ireland and Australia disagree (ρ = −0.77) and could not say which study
was atypical. A third AGD study, from a third region and laboratory, sides with Australia. That
fits the phase-1 reading that the Irish time course, with day-0 controls only, is the
atypical design.

Two cautions apply.
- The Scottish contrast compares more with less severe infection, not infected with naive
  fish.
- Hallmark profiles share a dominant axis of proliferation against structural programmes.
  The Canadian explant contrast, which has nothing to do with AGD, scores ρ = 0.76.
  Correlation of pathway scores alone does not establish shared biology.

### 3.3 Genetic provenance and sample identity

The discovery panel gave 52,193 candidate SNPs. The pre-registered filter keeps 246 of them.
It removes 6,739 (13%) as fixed heterozygotes, the signature of reads from two paralogues,
which the Ss4R duplication (§3.4) makes common. The filter also asks for coverage in every
dataset at once, so the dataset with the least gene coverage sets the sites for all of them:
PRJNA1244153, whose reads are 34-65% rRNA, and the four liver-profile runs of GSE179972.
Each question was therefore repeated on the sites informative for it, 1,729 to 5,289 per
dataset (post hoc; D-023, deviations). Both versions are reported, and the pre-registered
one is the primary result (Figure 14; `results/genotype/`).

**Lineage: both hypotheses hold.**
- *H-G1.* PC1, with 29% of the genotype variance, separates the anchors completely. The
  North American anchors lie at −14.8 to −9.7 and the European anchor at +5.5 to +6.6.
- *H-G2.* Every prediction is met (`lineage_by_dataset.tsv`):

| Dataset | Region | Prediction | Ancestry index, median (range) | Mitochondrial clade |
|---|---|---|---|---|
| PRJNA1116796 | Canada (Nova Scotia) | anchor, North American | 0.95 (0.90–1.00) | North American, 48/48 |
| PRJNA816922 | USA (Maine) | anchor, North American | 0.94 (0.80–1.00) | North American, 35/35 |
| GSE166760 | Australia (Tasmania) | North American | 0.90 (0.85–0.93) | North American, 11/11 |
| E-MTAB-8276 | Norway | anchor, European | 0.00 (0.00–0.00) | European, 35/35 |
| E-MTAB-8855 | Scotland | European | 0.17 (0.09–0.26) | European, 44/44 |
| PRJNA852873 | Scotland | European | 0.15 (0.07–0.20) | European, 24/24 |
| PRJNA552604 | Scotland | European | 0.13 (0.04–0.26) | European, 23/23 |
| GSE179972 | Ireland | European | 0.11 (0.02–0.22) | European, 30/30 |
| PRJNA1244153 | Chile | none | 0.07 (0.04–0.10) | European, 2/2 with a clade |

- *Agreement.* The mitochondrial clade agrees with the nuclear call in all 252 runs that
  have a clade. The two clades differ at 8.3 positions per kb, against 0.5 within a clade.
  Seven PRJNA1244153 runs cover too little of the 4,117-position mitochondrial core for a
  clade.
- *No hybrids.* The index values sit at the two ends. On the 23 primary diagnostic sites,
  two European runs (S37 of E-MTAB-8855, F505G of PRJNA552604) score 0.26, just inside the
  intermediate band, where one allele moves the index by about 0.04. On the 111 sites of
  the sensitivity analysis they score 0.15 and 0.17, and every run is clear of the band:
  European runs at most 0.20, North American runs at least 0.89. A first-generation hybrid
  would score about 0.5. European introgression has been found in North American farmed
  salmon (Bradbury et al. 2022). No North American-lineage run here carries a large European
  share, but low-level introgression would not show at this resolution.
- *Sensitivity.* On 3,037 sites, with 111 diagnostic, every call is the same and the two
  indices correlate at r = 0.996 (`sensitivity_lineage_by_dataset.tsv`).
- *Reference bias, as expected.* Homozygous non-reference genotypes are three to four times
  as common in the North American datasets (rate 0.18–0.19) as in the European ones
  (0.04–0.06), so the reference carries European alleles. Both lineages were called on the
  same sites, so this lowers accuracy for North American runs but does not create the split.
- *Two predictions with history.* The Tasmanian stock originates from North American wild
  stocks (Kijas et al. 2018), and the genotypes agree. Chilean farmed salmon descend from
  North American, Scottish and Norwegian imports (Barria et al. 2018). The Chilean fish of
  PRJNA1244153 are European.

*Exploratory: genetic distance between studies* (`exploratory_fst.tsv`; one run per
genetic individual).
- Hudson's Fst is 0.47–0.57 between the lineages, 0.12–0.19 within North America and
  0.09–0.22 within Europe.
- Tasmania is closest to the Nova Scotia dataset (0.12), and the three Scottish datasets are
  closest to each other (0.09–0.10).
- The Norwegian fish are the most distinct European sample (0.18–0.22), as expected of a
  sibship (see below).
- The Chilean fish are closest to the Irish fish (0.12). Barria et al. (2018) trace one
  Chilean population to the Norwegian Mowi strain, which reached Chile through Ireland.
  The strains of the Irish and Chilean fish here are not recorded, so this stays a
  hypothesis.
- RNA-seq genotypes at expressed SNPs are not comparable in absolute terms with array
  studies. Only the order of the values is interpreted.

**What the lineages mean for phase 1** (`theme_pairs_lineage.tsv`).
- Two of the three theme pairs cross the lineages: AGD (Ireland, European, against
  Australia, North American; Fst 0.49) and seawater (USA, North American, against Norway,
  European; Fst 0.57). In these two themes, region is aliased with study and with a deep
  split between lineages. The complex gill disease pair (Scotland, Chile) lies within the
  European lineage (Fst 0.18).
- Lineage does not explain the AGD disagreement. The Scottish AGD fish are European, like
  the Irish fish, yet side with the North American Tasmanian lesions (§3.2).
- The copy differences of Ss4R ohnologues replicate best between the two seawater studies
  (§3.4). That pair crosses the lineages, so the replication holds across them.

**Identity: the labelled duplicates are found, and the record has errors.**
- *Positive controls.* All 51 pairs labelled as one fish are one fish: 48 of 48 in
  PRJNA1116796 and 3 of 3 in GSE166760. No other pair in those datasets is. On the
  dataset-specific sites, these pairs give the range of true duplicates: kinship
  0.427–0.475 and discordance at most 0.034.
- *Unexpected pairs.* The prediction that no other two runs are one fish fails. The
  pre-registered analysis calls 22 such pairs, and the dataset-specific sites call 14
  (`flagged_pairs.tsv`):

| Dataset | Pairs | Unexpected same-individual pairs: pre-registered / dataset-specific | First-degree pairs | Median kinship |
|---|---|---|---|---|
| PRJNA1116796 | 1,128 | 0 / 0 | 26 | 0.05 |
| GSE166760 | 55 | 0 / 0 | 26 | 0.18 |
| PRJNA816922 | 595 | 0 / 0 | 16 | 0.07 |
| E-MTAB-8276 | 595 | 19 / 7 | 584 | 0.28 |
| E-MTAB-8855 | 946 | 0 / 0 | 2 | 0.00 |
| PRJNA852873 | 276 | 1 / 0 | 44 | 0.11 |
| PRJNA552604 | 253 | 1 / 1 | 27 | 0.07 |
| GSE179972 | 435 | 1 (110 pairs not estimable) / 5 | 121 | 0.14 |
| PRJNA1244153 | 36 | 0 (30 pairs not estimable) / 1 | 7 | 0.14 |

  First-degree pairs and median kinship are from the dataset-specific sites. A pair is not
  estimable when the two runs share fewer than 200 sites.

- *GSE179972: one control fish sequenced as two.* d00_F4 and d00_F5 have kinship 0.463 and
  discordance 0.019 on 3,722 sites, within the control range. Their expression profiles are
  the most similar of the 325 pairs in the analysis (r = 0.982). The 0 dpi control group
  therefore holds five fish, not six.
- *GSE179972: the liver-profile runs are 4 dpi fish.* Each of the four runs labelled d07_F2
  to d07_F5 matches one 4 dpi gill run, in order and with the fish number shifted by one:
  d07_F2 = d04_F1, d07_F3 = d04_F2, d07_F4 = d04_F3 and d07_F5 = d04_F4 (kinship
  0.436–0.456, discordance 0.018–0.036, 816–1,033 sites). This answers the question that
  D-023 left open. The four runs are not gill from four more 7 dpi fish. They are
  liver-profile libraries from four fish of the 4 dpi group, so the 7 dpi group has the two
  fish that phase 1 kept. On the pre-registered sites these pairs already had kinship
  0.48–0.50, but on 128–138 shared sites, fewer than the 200 the rule requires.
- *PRJNA1244153: one fish in both disease groups.* The damaged run GSM8880602 and the
  non-damaged run GSM8880604 come from one fish (kinship 0.449, discordance 0.029). The other
  four runs from affected fish come from four different fish. One pair is not enough for
  the pre-registered paired analysis, which needed three.
- *PRJNA552604: one unresolved pair.* F468G and F558G, both susceptible, have kinship 0.394
  and discordance 0.049. That is above every other pair that is not a duplicate (at most
  0.375), but below every labelled duplicate. Their expression profiles are the most
  similar of the 253 pairs (r = 0.971). The record gives them the same gill score (4) but
  different amoebic loads and weights, and the paper places all 23 fish in different
  full-sib families. F558G also has the highest heterozygosity and the highest median
  kinship with the other 22 fish. A library that mixes RNA from two fish produces both
  signs, but a duplicate with a poorer library cannot be excluded.
- *E-MTAB-8276: a sibship, not duplicates.* The seven pairs above the threshold all have
  lower kinship (0.354–0.375) and higher discordance (0.057–0.067) than any labelled
  duplicate. Six of the seven span two sampling days or two treatment groups. Of the 595
  pairs, 584 fall in the first-degree range (median kinship 0.28), so the fish are close
  relatives, most likely from one or a few full-sib families. Phase 1 noted genes that are
  switched on in some fish and off in others, "like genetic presence/absence or haplotype
  variation". Haplotypes segregating within a family would produce that pattern.
- *PRJNA852873.* The pair A42 and A43, flagged by the pre-registered analysis (0.361), is
  first-degree on the dataset-specific sites (0.308).
- *Across studies.* No fish appears in two datasets. None of the 29,092 cross-dataset pairs
  is the same individual, in either analysis; 26,868 of them share 200 sites on the
  pre-registered sites, and all of them on the dataset-specific sites. Thirteen pairs reach
  the first-degree range, at most 0.22. Three runs account for all of them, so they are
  not read as relatives.

**Effect on the differential expression** (`duplicate_de_check_summary.tsv`). Leaving out a
run always lowers power. Each fish of the affected group was therefore left out in turn, so
that leaving out a copy of the duplicate can be compared with leaving out another fish.
- *GSE179972.* Leaving out one copy of the duplicated control removes 9–27% of the
  significant genes. Leaving out another control changes the count by −28% to +21%, with a
  median of −12% to +3% per contrast. Leaving out d00_F5 gives the fewest genes in three of
  the four contrasts. That is the expected sign of a control group that looks more uniform
  than it is. The effect stays within what a single fish can do, and the fold changes do not
  move (Spearman ρ ≥ 0.987 against the primary analysis). The phase-1 conclusions stand. Any
  new analysis of this dataset should drop one of the two runs.
- *PRJNA552604.* Leaving out F468G or F558G leaves 5 or 3 significant genes, against 9 in the
  primary analysis. Leaving out each of the other ten susceptible fish leaves 2 to 184. The
  pair does not drive the result, but the gene count of §3.2 rests on single fish. This
  report uses the dataset through pathway and module scores, not through the gene count.

**Relatedness matters for replication.** Several studies sampled close relatives: the
Norwegian fish are a sibship, and half of the Tasmanian pairs of different fish and more than
a quarter of the Irish pairs fall in the first-degree range. Their fish are not independent draws from a farmed
population. A response seen in them may be specific to the family that was sampled. The
fish of E-MTAB-8855, which supply the site and fish variances of the power analysis (§3.6),
are nearly unrelated: 2 of 946 pairs are first-degree. That analysis therefore describes an
outbred commercial population.

### 3.4 Ss4R ohnologues: copies respond alike, and their differences replicate

**The map** (`results/ohnologues/`).
- From 42,779 protein-coding genes, MCScanX found 326 collinear blocks and 14,515
  one-to-one anchor pairs.
- 10,288 pairs pass the Ss4R rule; 8,798 of them also pass with bit scores instead of
  identities.
- Protein identity has a median of 93.5% (interquartile range 87.6–97.4%), against 87.8% for
  anchor pairs that fail the rule.
- 98.5% of the pairs lie on 28 pairs of chromosomes.
- The seven chromosome pairs with the most similar copies (median identity 96.3–97.7%) are
  ssa03–06, 11–26, 16–17, 07–17, 02–05, 02–12 and 04–08. Lien et al. 2016 report the seven
  pairs of arms with delayed rediploidization as 2p–5q, 2q–12qa, 3q–6p, 4p–8q, 7q–17qb,
  11qa–26 and 16qb–17qa. The two lists name the same seven chromosome pairs, which validates
  the map independently.

**Separability.** 9,720 of 10,235 simulated pairs are separable.
- Single-end reads leak more than 5% to the other copy in 180 pairs, paired-end reads in 21
  and 3'-end reads in 466.
- Separability falls with identity: 98.6% of pairs below 95% protein identity are
  separable, against 74.4% of pairs at 99.5% or more. Copy-specific analysis therefore has a
  blind spot in the youngest duplicates, the regions of delayed rediploidization.

**Positive control.** The more expressed copy of a pair is the same across datasets:
log2(TPM_A/TPM_B) correlates at median ρ = 0.77 (range 0.63–0.92) between datasets.

**Co-response (Q-O1, Q-O2).**
- Across the 24 contrasts, the two copies' Wald statistics correlate at a median of 0.55
  (interquartile range 0.28–0.75; 5,073 separable pairs with at least 12 usable contrasts;
  Figure 11a).
- Matched random pairs give medians of 0.00 to 0.02 in 1,000 sets, and no set reaches the
  observed value.
- More identical pairs co-respond somewhat more (Spearman ρ = 0.19 between protein identity
  and profile correlation).

**Reproducible copy differences (Q-O3, the main test).**

| Pair of studies | ρ (copy difference) | p | Rank of 248 | ρ (pair means) | Pairs divergent in both: same copy / expected by chance |
|---|---|---|---|---|---|
| Seawater: USA vs Norway | 0.35 | < 10⁻⁴ | 1 | 0.40 | 48 of 48 / 6.8 |
| Gill damage: Scotland vs Chile | 0.17 | < 10⁻⁴ | 13 | 0.37 | 4 of 4 / 0.1 |
| AGD: Ireland vs Australia | −0.21 | < 10⁻⁴ | 241 | −0.54 | 9 of 64 / 10.3 |
| *Exploratory:* USA vs Canada | −0.05 | 0.005 | 146 | −0.06 | 3 of 8 / 2.2 |
| *Exploratory:* Norway vs Canada | −0.12 | < 10⁻⁴ | 193 | −0.23 | 10 of 30 / 8.2 |

Rows use separable pairs (`copy_specific_reproducibility.tsv`).

- **The prediction holds for the pre-specified pairs.** Copy differences are reproducible:
  in the same direction where the two studies agree on the overall response, and reversed
  where, as for AGD, they disagree.
- **Context, added after D-024** (Figure 11b). Over all 248 pairs of contrasts from different
  studies, the correlation of copy differences tracks the correlation of pair means
  (Pearson r = 0.87, slope 0.48). Copy differences are reproducible to about half the extent
  that the response of the pair itself is.
- **Robustness.** Restricted to pairs whose copies differ less than two-fold in expression,
  the seawater correlation is 0.32 and the gill-damage one 0.15. Unequal expression does not
  drive the result.
- **The replicated seawater pairs.** The 48 seawater pairs with the same divergent copy in
  both studies (`replicated_divergent_pairs.tsv`) include, by RefSeq product name:
  - ion and solute transporters (potassium inward rectifier channel 15, a V-type proton
    ATPase subunit a, monocarboxylate transporter 9, neutral amino-acid transporters);
  - polyamine enzymes (ornithine decarboxylase 1, diamine acetyltransferase 1);
  - delta-like 4 and a forkhead box I3 gene.

  In 46 of the 48, both copies change in the same direction by unequal amounts. In two, the
  copies change in opposite directions in one study.

**Interpretation.** Bulk tissue cannot separate two causes of a copy-specific response:
different regulation in the same cells, or expression in different cell types whose
proportions change (D-024). Either is divergence between the copies. The result has a
practical consequence. Collapsing ohnologues before analysis, as phase 1 did for pathway
enrichment, discards a reproducible signal. A gene-level meta-analysis of salmon should keep
the copies apart wherever they are separable.

### 3.5 A tissue-damage programme that replicates but is not specific

The Australian lesion signature (437 up, 480 down) replicates as predicted in all three
target contrasts (`results/lesion_signature/replication.tsv`; Figure 12):

| Contrast | NES up / down | Signature genes with the expected sign |
|---|---|---|
| Scotland AGD, susceptible vs resistant | 3.24 / −3.41 | 87% |
| Chile, damaged tissue vs healthy fish | 3.51 / −2.50 | 75% |
| Chile, damaged vs non-damaged tissue | 3.14 / −2.19 | 69% |

**Severity.** Across the 23 Scottish fish, the module score rises with mean gill score
(ρ = 0.44, one-sided p = 0.018) and falls with the amoebic-load Ct (ρ = −0.45, p = 0.015),
as predicted (`severity.tsv`). The known confounder, body weight, points the same way
(ρ = −0.40, two-sided p = 0.058). Severity and size are therefore not separated.

**Other contrasts.**
- **Ireland (no prediction).** All four time points reverse: 26–35% of signature genes have
  the expected sign. This is the phase-1 AGD disagreement, again.
- **Negative controls: the test fails.** Five of the seven negative controls also meet the
  replication criterion: seawater in the USA and Norway, poly I:C in loch-reared fish, and
  handling stress in both salinities. Canada reverses. The RAS poly I:C contrast gives no
  fgsea p-value for the down set.
- At gene level, 56–69% of signature genes move as expected in the negative controls,
  against 69–87% in the predicted contrasts.

**Conclusion.** The signature is real and replicates across diseases, regions and
laboratories. It is not specific to lesions. It marks a general state of gill activation,
which damaged tissue shows most strongly. By product name, the 164-gene replicated core
(`replicated_core.tsv`) contains:
- up: lipid-mediator enzymes (lipoxygenases, a cytosolic phospholipase A2), an
  antimicrobial peptide (cathelicidin), epidermal structural proteins;
- down: basement-membrane collagen IV chains.

### 3.6 The variance ladder and the design of a regional study

**The ladder** (mean variance of log2 CPM across genes; `results/variance/ladder.tsv`;
Figure 13a).

| Level | Source | Mean (median) | Degrees of freedom per gene |
|---|---|---|---|
| Tank | PRJNA852873, six tanks nested in origin | 0.016 (0.004) | 4 |
| Farm site | E-MTAB-8855, three farms | 0.043 (0.010) | 2 |
| Fish | eight datasets, residual | 0.19–0.39 (0.07–0.13) | 6–40 |
| Study | seven datasets without the 3'-end one | 0.365 (0.226) | 6 |

Three points follow.

- **H-P1 is not supported.** For the median gene, the farm variance is a tenth of the
  between-fish variance (0.010 against 0.109). Only 8% of genes have a farm variance at
  least as large as their fish variance. Three farms are few, but the direction is clear.
- **The between-study variance is 8.5 times the between-farm variance.** The farms differ in
  hatchery, sampling month and water temperature (Król et al. 2020), yet differ far less than
  studies do. Most of what separates studies is therefore not the kind of variation that
  separates farms in a region: it is protocol, laboratory and design. This is a quantitative
  form of the phase-1 conclusion.
- **Tanks add little.** The tank variance is small (0.016) next to the fish variance within
  tanks (0.21).

**Power** (two-fold regional difference, α = 0.001; `results/variance/power.tsv`;
Figure 13b).

| Sites per region | 3 fish per site | 6 fish per site | 12 fish per site |
|---|---|---|---|
| 3 | 0% | 0% | 0.5% |
| 4 | 26% | 57% | 74% |
| 5 | 62% | 81% | 88% |
| 6 | 79% | 89% | 93% |

Values are the share of genes with at least 80% power.

- **H-P2 holds.** With three or fewer sites per region, under 1% of genes reach 80% power,
  however many fish are sampled.
- Half the genes need four sites with six fish each, or five sites with three.
- For a typical gene (mean components), six sites of six fish give 81% power.
- Beyond six fish per site, more fish buy little; more sites buy much.
- Smaller effects need more sites. A 1.5-fold difference reaches 80% power for 47% of genes
  with six sites and 84% with ten (six fish each).
- The formulas agree with simulation to within 0.002 (`simulation_check.tsv`).

**Pseudo-replication** (Figure 13c). A test that treats the fish of a region as independent
has a false-positive rate of 0.003, 0.010 and 0.034 at a nominal 0.001, with 3, 6 and 12 fish
per site (simulated, typical gene). Sampling more fish per site makes it worse.

**An empirical case** (post hoc; `tank_unit_summary.tsv`). The rearing contrast of PRJNA852873
gives 1,607 genes in phase 1 (control fish) and 3,029 in stimulated fish. With the three tanks
of each origin as the units, it gives 1,254 and 1,105. The rearing effect on unstimulated
gills is robust. In stimulated fish, two-thirds of it rests on fish-level replication.
Rearing origin is also aliased with a single freshwater site per system (D-027), so these
remain site effects, not system effects.

### 3.7 Phase 2b: do the copies divide the gill's cell types?

*Specified in D-030 and committed before it was run (commit `0905c5a`). Results in
`results/cell_partition/`; Figure 15.*

**The atlas.** The eight deposited matrices hold 19,709 nuclei, 19,610 after quality
control. Of the deposited genes, 29,267 map to fSalSal1 genes through NCBI GeneID. Leiden
clustering gives 23 clusters of 76 to 2,673 nuclei. The pre-registered marker rule picks two
ionocyte clusters. Cluster 2 has the highest marker score (1,687 nuclei). The genes most
specific to cluster 17 (431 nuclei) are ion transporters: SLC26A6, the chloride channel
ClC-2, the sodium bicarbonate cotransporter NBCe1 and a sodium/hydrogen exchanger.
Other clusters have the expected signatures of T cells, neutrophils, macrophages, dendritic
cells, endothelium, fibroblasts, smooth muscle and skeletal muscle (`clusters.tsv`). The
ionocyte share of the fish is 11.0% at T1, 8.6% at T2, 11.6% at T3 and 12.0% after 24 h
in seawater (T4). The two fish at T4 lie at 10.6% and 13.5%, within the range of the
fresh-water fish.

**H-C1, partitioning (descriptive).** 4,640 separable pairs have both copies mapped and
expressed in the atlas. In 46.9% of them (95% bootstrap interval 45.4–48.2%), the two
copies' profiles across the 23 clusters are less alike than each copy's profile is to
itself in the other fish. The comparison is conservative: whole-data profiles are set
against split-half reliabilities. The median copy similarity is 0.32, against a median
reliability of 0.50. Partitioning hardly depends on sequence divergence: protein identity
and copy similarity correlate at ρ = 0.04.

**H-C2, partitioning and co-response: holds.** Across 4,035 pairs, the more alike the two
copies' cell-type profiles, the more alike their responses in the bulk studies of D-024:
partial Spearman ρ = 0.24 (p = 4 × 10⁻⁵⁵), with the pair's expression level and protein
identity held constant (raw ρ = 0.27). Copies expressed in the same cells respond alike;
copies that divide the cell types respond differently (Figure 15c).

**H-C3, composition and the seawater copy differences: not interpretable.** The
pre-registered positive control failed. Across genes, the composition-only seawater
response does not track the bulk seawater response: ρ = −0.04 for the USA study and +0.09
for Norway, where both had to be positive. By the rule of D-030, H-C3 is not interpreted.
For completeness, the main test was null too:
- copy differences predicted from composition against the bulk copy differences:
  ρ = −0.03 (p = 0.12) and +0.01 (p = 0.69);
- the two seawater contrasts rank 16th and 10th of 24;
- 19 of the 44 replicated seawater pairs in the atlas have a predicted difference of the
  same sign as the bulk one (one-sided binomial p = 0.85).

The reason is visible in Figure 15b: 24 h of seawater does not change the ionocyte share,
so composition has nothing to predict. Nor does the atlas's own 24 h response resemble the
bulk studies: the gene-level correlation of T4 against T3 with the bulk seawater response
is 0.02 (USA) and 0.05 (Norway). The atlas therefore cannot decide whether the replicated
seawater copy differences arise within cells or from composition. That they are not a
24 h composition shift is the most it shows, and only for this stock. The 44 replicated
pairs are partitioned somewhat more often than other pairs: 61% against 47%
(Fisher p = 0.07).

*Exploratory, added after these results were seen* (`exploratory_ionocyte_share.tsv`).
The difference between the copies' ionocyte shares was set against the bulk copy
differences of all 24 contrasts. In the disease contrasts, the copy with more ionocyte
expression loses ground against its partner:
- Irish AGD, 7–16 dpi: ρ = −0.06 to −0.11;
- Chilean damaged tissue: −0.09 and −0.10;
- Scottish PGD 3 against 1: −0.07;
- Australian lesions: −0.04 and −0.05 (all p ≤ 0.007).

The seawater contrasts show nothing (−0.03 to +0.02). At the gene level, ionocyte-enriched
genes fall in the Irish and Chilean disease contrasts (ρ = −0.11 to −0.23) but rise in the
Australian ones (+0.07 to +0.11). A loss of ionocytes from damaged gills would fit the pair
pattern, but the mixed gene-level picture and the post hoc status leave it as a hypothesis.

### 3.8 Phase 2b: what is the unresolved Scottish pair?

*Specified in D-029 and committed before it was run (commit `0905c5a`, model deviation in
`c40bc5f`, also before any run). Results in `results/genotype/mixture/`; Figure 16.*

Five runs were read to 6 M spots, twelve times the depth of D-023. For an ordered pair
X → Y, the test takes the sites where X is homozygous and counts the reads of Y that carry
the allele X lacks. A clean duplicate shows only sequencing errors. A library mixed with a
second fish shows that allele at a low share. A different fish shows it at about half or
all of the reads. The rates at which a different fish carries the allele are set by the
calibration pair F468G → F493G: heterozygous at 8.3% of X-homozygous sites, homozygous at
1.8%.

**Pre-registered result: not interpretable.** One calibration fails:
- The different-fish calibration passes in both directions: F468G and F493G are different
  fish (foreign weight 0.085–0.093).
- The duplicate calibration (GSE179972 d00_F4 and d00_F5, one fish by D-028) should come
  out "same fish, clean". It does not: α = 0.030 in one direction and 0.035 in the other,
  with narrow intervals that end at or above the 0.03 limit. The model reads site-specific
  noise, such as reads from paralogues, as a second fish at about 3%.

By D-029, the pair is therefore not interpreted. Its numbers on the pre-registered sites
(depth ≥ 20) are:
- F468G → F558G: α = 0.225 (interval 0.225–0.23), foreign weight 0.016;
- F558G → F468G: α = 0.030, the same floor as the duplicate.

**Post hoc reading.** With depth ≥ 50 in both runs, the noise floor drops to α = 0.025,
and every calibration passes. The duplicate is "same fish, clean" in both directions, and
the different fish is "different fish" in both. The pair then reads exactly as a mixed
library would:
- F468G → F558G: second fish mixed in, α = 0.22 (0.22–0.225);
- F558G → F468G: same fish, clean, α = 0.025.

The library labelled F558G therefore carries the genome of fish
468, which makes up about 78% of its RNA, plus about 22% of another fish's RNA. This
explains the three signs of D-028:
- the kinship of 0.39, between that of a duplicate and that of a full sib;
- the excess heterozygosity of F558G;
- its raised kinship with every fish of the dataset.

This is a post hoc reading, so it is reported as such, and the leave-one-out check of D-028
still holds: the pair does not drive the differential expression of PRJNA552604.

**Which fish is mixed in?** *Specified in D-032 and committed before any candidate run was
aligned (commit `e71fe75`); Figure 17.* The other 21 PRJNA552604 fish were read to 3 M
spots, and each was scored as the second fish: the log-likelihood ratio (LLR) of a model
that uses its own genotypes against a model that uses population rates.
- *Positive control.* In a synthetic library of 80% F468G and 20% F493G, F493G is identified:
  LLR = +1,669, α = 0.19, and the next candidate scores −8,162.
- *Negative control.* With 20% of an Irish fish that is not a candidate, no fish is
  identified (best LLR −8,201).
- *F558G.* No candidate is identified. On 7,030 informative sites, every candidate predicts
  the reads of F558G far worse than population rates do (LLR −18,766 to −30,330).

The second fish is therefore not one of the sequenced fish. Fish 558 itself, whose only
library is F558G, is the simplest candidate, but the data cannot show it. Whichever fish it
is, the library labelled F558G is mostly fish 468's RNA.

## 4. Discussion

**What is new.**
1. **A verified public record, with a confirmed data-quality problem.** The four liver runs
   of GSE179972 are liver in the authors' own counts. This is a self-contained finding for
   the data curators, and the evidence table is ready to share (owner's decision;
   `HANDOFF.md`).
2. **A genotype audit of the samples.** The reads carry enough genotype information to
   check every sample's lineage and identity, at about three minutes per run. In this
   record the audit found what no record states: a duplicated control and the origin of the
   liver-profile runs in GSE179972, one fish in two disease groups in Chile, and a sibship
   in Norway. It also showed that two of the three regional comparisons cross the
   continental lineages. Any meta-analysis of public salmon RNA-seq could run the same
   check.
3. **A third AGD study arbitrates.** It sides with the Australian lesions against the Irish
   time course, which supports a design explanation for the strongest disagreement of
   phase 1. The genotypes rule out lineage as the explanation: the Scottish and Irish fish
   are both European.
4. **Reproducible duplicate divergence.** As far as our search found, this is the first test
   of whether copy-specific responses of salmonid ohnologues replicate between independent
   studies. They do, in proportion to how well the response itself replicates.
   - The map reproduces the known regions of delayed rediploidization without being told
     about them.
   - The separability analysis shows where copy-specific inference is unsafe.
   - Phase 2b links the bulk responses to cell types. In the gill atlas, nearly half of the
     expressed pairs divide the cell types between the copies, and such pairs respond less
     alike in bulk tissue. As far as our search found, this is the first estimate of how
     often Ss4R copies are partitioned among the cell types of one organ.
5. **A shared gill-activation programme**, which replicates across AGD and complex gill
   disease in three regions. The failed negative controls show it is not lesion-specific.
   That is a warning for any "lesion signature" taken from a single study.
6. **Numbers for a regional study.** Phase 1 recommended sites nested in regions. Phase 2 puts
   numbers on it:
   - at least four to five sites per region, six fish per site;
   - analysis on site means;
   - three sites per region are not enough, whatever the number of fish.

**A design for the regional question**, replacing phase 1 §4.1 point 1:
- six farm sites per region, six fish per site;
- one common stock, with every fish genotyped to confirm identity and relatedness, and
  unrelated fish or recorded families;
- matched sampling week, time-matched controls;
- one library protocol, with processing batches balanced across regions;
- analysis on site means, or with site as a random effect.

This gives 81% power for a two-fold difference in a typical gene at α = 0.001. Genes with
high site-to-site variance need more sites, and 1.5-fold differences need about ten.

## 5. Limitations

- **Few units for the variance components.** Three farms and six tanks are few. Single-gene
  components are noisy (28% and 40% of the raw site and tank estimates are negative). Only
  genome-wide distributions are interpreted. The farms of E-MTAB-8855 may not be typical.
- **Study variance compares unlike groups.** The baseline groups differ in life stage and
  sample type as well as protocol. The study variance is a description of the public record,
  not a component of a designed study.
- **Hallmark correlations.** Profiles share a dominant axis, so pathway-level agreement
  (§3.2) is weaker evidence than it looks.
- **Ohnologue analysis.** It cannot tell regulatory divergence from cell-type divergence. It
  misses the most similar pairs (74% separable at ≥ 99.5% identity). It depends on the
  fSalSal1 annotation.
- **Lesion signature.** It is not specific. Severity is confounded with weight. Only the
  Scottish AGD dataset was untouched before the test.
- **Genotypes from RNA.** Allele-specific expression, uneven coverage and reads from
  paralogues all distort RNA-seq genotypes. The pre-registered filter left 246 sites, and
  the dataset-specific sites that answered two of the identity questions were chosen after
  the primary results were seen. The ancestry index rests on three anchor datasets, with no
  external reference panel. The signs of a mixed library are descriptive, and the
  F468G/F558G pair stays unresolved. The Fst values are exploratory, and a sibship inflates
  the values of its dataset.
- **Post hoc additions** are labelled: the AGD concordance of the ninth dataset, the
  background and balanced-expression checks of the ohnologue test, the gene-level summaries
  of the signature test, the tank-unit reanalysis, the genotype sensitivity analyses and
  Fst matrix, and, in phase 2b, the depth-50 reading of the mixture test and the
  ionocyte-share comparison.
- **Phase 2b.** The atlas is of nuclei, from two fish per state, of a stock other than those
  of the bulk studies; its own seawater response does not resemble theirs, so the composition
  test of the seawater copy differences could not be made. The reading of the Scottish pair
  rests on a depth threshold chosen after the pre-registered calibration failed. The
  ionocyte-share pattern in the disease contrasts is post hoc.
- **Open records.** The library protocol of PRJNA816922 could not be read: the article's
  host is outside the allowed network. Eight notes on six datasets that were not reprocessed
  remain open (`HANDOFF.md` §3).

## 6. Conclusions

1. **The records hold.** Every checked claim is confirmed, every sample label matches its
   repository record, and the four liver runs are liver in the authors' own counts.
2. **Lineage is a third alias, and the samples needed auditing.** Two of the three regional
   comparisons also compare the two continental lineages. The genotypes found a duplicated
   control and mislabelled liver-profile runs in GSE179972, and a sibship in Norway. Deep
   genotypes show that one Scottish library (F558G) is mostly another fish's RNA (phase 2b,
   post hoc). The effect on the published contrasts is small.
3. **The AGD disagreement looks like design.** A third AGD dataset agrees with the Australian
   lesions, not with the Irish time course, although the Irish and Scottish fish share a
   lineage.
4. **Duplicate divergence is reproducible.** Ss4R ohnologues mostly respond alike. Their
   differences replicate between studies, so the copies should not be collapsed in salmon
   meta-analysis.
5. **The damage programme is not lesion-specific.** It replicates across diseases and
   regions, but marks general gill activation.
6. **Copies divide the cell types (phase 2b).** In the gill atlas, nearly half of the
   expressed Ss4R pairs are partitioned among cell types, and partitioned copies respond less
   alike. The replicated seawater copy differences are not a 24 h composition shift in the
   atlas fish; whether they arise within cells remains open.
7. **A regional study needs sites.** Studies differ 8.5 times more than farms do. A
   regional study needs four to six sites per region with about six fish per site, analysed
   at the site level.

## Data, code and AI-use statement

All inputs are public. Records read in phase 2 are listed in
`docs/data_access_and_provenance.md` and cached, not committed, under `work/records/`. The
analyses were written and run by an AI assistant (Claude Code) and specified in advance in
`DECISIONS.md` (commit `12de167`). Reproduction steps are in `README.md`.

## References

Verified against PMC or PubMed unless marked †; see `docs/references_verification.tsv`.

- Barria A, et al. Population genomic structure and genome-wide linkage disequilibrium in
  farmed Atlantic salmon using dense SNP genotypes. Front Genet. 2018;9:649.
- Botwright NA, et al. Host-parasite interaction of Atlantic salmon and the ectoparasite
  *Neoparamoeba perurans* in amoebic gill disease. Front Immunol. 2021;12:672700.
- Bradbury IR, et al. Genomic evidence of recent European introgression into North American
  farmed and wild Atlantic salmon. Evol Appl. 2022;15:1436-1448.
- Buchfink B, Reuter K, Drost HG. Sensitive protein alignments at tree-of-life scale using
  DIAMOND. Nat Methods. 2021;18:366-368.
- Culbert BM, et al. Regulation and function of the gill corticotropin-releasing factor system
  during osmoregulatory disturbances in Atlantic salmon. J Exp Biol. 2025;228:jeb248168.
- Dalziel AC, et al. Origins and functional diversification of salinity-responsive Na+,K+
  ATPase α1 paralogs in salmonids. Mol Ecol. 2014;23:3483-3503.
- Danecek P, et al. Twelve years of SAMtools and BCFtools. Gigascience. 2021;10:giab008.
- Gillard GB, et al. Comparative regulomics supports pervasive selection on gene dosage
  following whole genome duplication. Genome Biol. 2021;22:103.
- Grimholt U, Fosse JH, Sundaram AYM. Selective stimulation of duplicated Atlantic salmon MHC
  pathway genes by interferon-gamma. Front Immunol. 2020;11:571650.
- Kijas J, et al. Evolution of sex determination loci in Atlantic salmon. Sci Rep.
  2018;8:5664.
- Korsunsky I, et al. Fast, sensitive and accurate integration of single-cell data with
  Harmony. Nat Methods. 2019;16:1289-1296.
- Korotkevich G, et al. Fast gene set enrichment analysis. bioRxiv 060012 †.
- Król E, et al. Integration of transcriptome, gross morphology and histopathology in the gill
  of sea farmed Atlantic salmon: lessons from multi-site sampling. Front Genet.
  2020;11:610.
- Lazic SE. The problem of pseudoreplication in neuroscientific studies: is it affecting your
  analysis? BMC Neurosci. 2010;11:5.
- Lien S, et al. The Atlantic salmon genome provides insights into rediploidization. Nature.
  2016;533:200-205.
- Lorgen-Ritchie M, et al. Impact of freshwater rearing history on Atlantic salmon gill
  response to viral stimulation post seawater transfer. Fish Shellfish Immunol.
  2024;150:109653.
- Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq
  data with DESeq2. Genome Biol. 2014;15:550.
- Manichaikul A, et al. Robust relationship inference in genome-wide association studies.
  Bioinformatics. 2010;26:2867-2873.
- Monette MY, Velotta JP. Network analysis reveals that acute stress exacerbates gene
  regulatory responses of the gill to seawater in Atlantic salmon. J Exp Biol.
  2022;225:jeb242424.
- Robertson FM, et al. Lineage-specific rediploidization is a mechanism to explain time-lags
  between genome duplication and evolutionary diversification. Genome Biol. 2017;18:111.
- Robledo D, et al. Characterising the mechanisms underlying genetic resistance to amoebic
  gill disease in Atlantic salmon using RNA sequencing. BMC Genomics. 2020;21:271.
- Smyth GK. Linear models and empirical Bayes methods for assessing differential expression
  in microarray experiments. Stat Appl Genet Mol Biol. 2004;3:Article3.
- Talbot A, et al. Investigation of the transcriptomic response in Atlantic salmon gill
  exposed to *Paramoeba perurans* during early onset of disease. Sci Rep. 2021;11:20682.
- Traag VA, Waltman L, van Eck NJ. From Louvain to Leiden: guaranteeing well-connected
  communities. Sci Rep. 2019;9:5233.
- Varadharajan S, et al. The grayling genome reveals selection on gene expression regulation
  after whole-genome duplication. Genome Biol Evol. 2018;10:2785-2800.
- Vasimuddin M, et al. Efficient architecture-aware acceleration of BWA-MEM for multicore
  systems. IPDPS 2019:314-324 †.
- Vidal M, et al. Modulation of immune response and tissue repair mechanisms in the gill
  filaments of Atlantic salmon affected by complex gill disease in a marine open sea-cage
  environment. Fish Shellfish Immunol. 2025;166:110605.
- Wang Y, et al. MCScanX: a toolkit for detection and evolutionary analysis of gene synteny
  and collinearity. Nucleic Acids Res. 2012;40:e49.
- West AC, et al. Immunologic profiling of the Atlantic salmon gill by single nuclei
  transcriptomics. Front Immunol. 2021;12:669889.
- Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data
  analysis. Genome Biol. 2018;19:15.
