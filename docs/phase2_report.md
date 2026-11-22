# What public Atlantic salmon gill RNA-seq can still show: verified records, duplicated genes, a tissue-damage programme and the design of a regional study

*Phase-2 report, draft for internal review, 2026-11-22. AI-assisted (Claude Code;
`DECISIONS.md` D-007). Not peer reviewed, not submitted. It follows
`docs/feasibility_report.md` (phase 1). Every number below comes from a committed file under
`results/` or `data/`. The analyses were specified in `DECISIONS.md` D-020 to D-026 and
committed (commit `12de167`) before any of their results existed. Additions made later are
labelled as such.*

## Abstract

Phase 1 showed that a regional effect on the Atlantic salmon gill transcriptome cannot be
estimated from public RNA-seq data, because every study comes from one region. Phase 2 asks
what the same data can still show. It has four strands.

**Verification.** Repository records were read for the first time. Of 33 claims about them,
33 were confirmed, and 132 of 132 sample labels match GEO or ArrayExpress. Four runs of
GSE179972 that phase 1 identified as liver are liver in the authors' own deposited count
matrix as well: 17–25% of their counts fall in a liver marker panel, against at most 0.02%
in the other 26 samples. The transcript reference of phase 1 was identified as RefSeq
release GCF_965601325.2-RS_2026_09.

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

[Genetic provenance: completed in §3.3 when the genotype run finishes.]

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
  - Reads are aligned with bwa-mem2 to one transcript per gene plus the mitochondrial
    genome NC_001960.1. Only primary alignments with MAPQ ≥ 30 are kept.
  - Per run: 300 Mb of sequence in a discovery panel (the first four runs of each of the
    nine datasets) and 150 Mb elsewhere.
  - Candidate SNPs are called jointly on the panel with bcftools, in 4,275 genes expressed
    in all eight phase-1 datasets.
  - Genotypes come from allele counts (depth ≥ 8), followed by site filters, a PCA fitted on
    one run per fish, an ancestry index at sites diagnostic between the anchor datasets,
    KING-robust kinship (Manichaikul et al. 2010) and mitochondrial consensus sequences.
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
  had to be re-run.
- **The liver runs.** In the authors' own count matrix (featureCounts against the genome,
  deposited in GEO), samples T5_GAGD2 to T5_GAGD5 have 17.4–24.6% of their counts in the
  liver panel and 43–78 counts per million in the gill panel. The other 26 samples have at
  most 0.02% and 4,630–9,709 counts per million
  (`data/metadata/record_verification/GSE179972_author_counts_panels.tsv`). The finding
  therefore does not depend on this project's pipeline or on the SRA upload. All four are
  labelled gill, 7 dpi, in GEO.
- **The reference.** 96,336 of the 96,661 phase-1 transcripts are identical to release
  GCF_965601325.2-RS_2026_09 (assembly fSalSal1), against 5,901 for the Ssal_v3.1 release
  (`data/reference/refseq_release_check.json`). The release's 20,387 other accessions are
  all exact duplicates of extracted sequences, which the BLAST database stores once.
- **Scores.** Five rubric scores rose (`score_changes.tsv`). No dataset changed class.

### 3.2 A ninth dataset: AGD severity in Scotland

PRJNA552604 passed every phase-1 check: no read-QC or tissue flag, and 91.6% of reads
mapped. With 11 resistant against 12 susceptible fish, nine genes reach adjusted p < 0.05.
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

[Completed when the genotype run finishes.]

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

## 4. Discussion

**What is new.**
1. **A verified public record, with a confirmed data-quality problem.** The four liver runs
   of GSE179972 are liver in the authors' own counts. This is a self-contained finding for
   the data curators, and the evidence table is ready to share (owner's decision;
   `HANDOFF.md`).
2. **A third AGD study arbitrates.** It sides with the Australian lesions against the Irish
   time course, which supports a design explanation for the strongest disagreement of
   phase 1.
3. **Reproducible duplicate divergence.** As far as our search found, this is the first test
   of whether copy-specific responses of salmonid ohnologues replicate between independent
   studies. They do, in proportion to how well the response itself replicates.
   - The map reproduces the known regions of delayed rediploidization without being told
     about them.
   - The separability analysis shows where copy-specific inference is unsafe.
4. **A shared gill-activation programme**, which replicates across AGD and complex gill
   disease in three regions. The failed negative controls show it is not lesion-specific.
   That is a warning for any "lesion signature" taken from a single study.
5. **Numbers for a regional study.** Phase 1 recommended sites nested in regions. Phase 2 puts
   numbers on it:
   - at least four to five sites per region, six fish per site;
   - analysis on site means;
   - three sites per region are not enough, whatever the number of fish.

**A design for the regional question**, replacing phase 1 §4.1 point 1:
- six farm sites per region, six fish per site;
- one common stock;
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
- **Post hoc additions** are labelled: the AGD concordance of the ninth dataset, the
  background and balanced-expression checks of the ohnologue test, the gene-level summaries
  of the signature test, and the tank-unit reanalysis.
- **Open records.** The library protocol of PRJNA816922 could not be read: the article's
  host is outside the allowed network. Five notes on datasets that were not reprocessed
  remain open (`HANDOFF.md` §3).

## 6. Conclusions

1. **The record holds.** Every checked label of the public record is correct, and the four
   liver runs are confirmed.
2. **The AGD disagreement looks like design.** A third AGD dataset agrees with the Australian
   lesions, not with the Irish time course.
3. **Duplicate divergence is reproducible.** Ss4R ohnologues mostly respond alike. Their
   differences replicate between studies, so the copies should not be collapsed in salmon
   meta-analysis.
4. **The damage programme is not lesion-specific.** It replicates across diseases and
   regions, but marks general gill activation.
5. **A regional study needs sites.** Studies differ 8.5 times more than farms do. A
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
- Varadharajan S, et al. The grayling genome reveals selection on gene expression regulation
  after whole-genome duplication. Genome Biol Evol. 2018;10:2785-2800.
- Vasimuddin M, et al. Efficient architecture-aware acceleration of BWA-MEM for multicore
  systems. IPDPS 2019:314-324 †.
- Vidal M, et al. Modulation of immune response and tissue repair mechanisms in the gill
  filaments of Atlantic salmon affected by complex gill disease in a marine open sea-cage
  environment. Fish Shellfish Immunol. 2025;166:110605.
- Wang Y, et al. MCScanX: a toolkit for detection and evolutionary analysis of gene synteny
  and collinearity. Nucleic Acids Res. 2012;40:e49.
