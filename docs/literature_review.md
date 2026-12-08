# Literature review: public Atlantic salmon gill transcriptomes and what they can say about regions

> Every citation below was checked against its
> PubMed Central record (DOI ↔ PMCID), except those marked †, which could not be verified in this
> session. Statements about a study's design, location or results come from the study's own full
> text or repository records, unless stated otherwise. Items marked **[VERIFY]** still need human
> confirmation. Verification table: `docs/references_verification.tsv`.

## 1. Scope and search strategy

**Question.** Which public gill RNA-seq datasets exist for *Salmo salar*? Where did the fish come from?
Can the datasets support within-study analyses and controlled comparisons between regions?

**Repository search (systematic).** We scanned the complete NCBI SRA metadata snapshot of
2026-10-27 (44,994,852 runs; `data/metadata/sra_snapshot/`). It contained 28,299 *S. salar* runs.
Of these, 16,487 were RNA-seq runs in 217 BioProjects. Runs whose sample *tissue-type* fields
mention gill numbered 4,942, in 38 BioProjects
(`data/curated/inventory/discovery_funnel.tsv`). Matching on tissue fields only was a
deliberate choice: one AGD study labels head-kidney samples with the disease name
"amoebic **gill** disease" (§7).

**Literature search.** We searched the web for each candidate's accession and design.
Every candidate publication was then checked in the PMC open-access full text
(`sgr.pmc`, `data/metadata/literature_evidence/`), looking for the accession in its data
availability statement. GEO, ArrayExpress/BioStudies, ENA, Europe PMC and Crossref could not
be reached from the session (DECISIONS.md D-002). Repository series descriptions were
therefore not read directly; this is the main limitation of the review.

## 2. Why the gill

The teleost gill handles gas exchange, osmotic and ionic regulation, acid–base balance and
nitrogenous waste excretion. Because of its large interface with the water, it is also a
primary mucosal defence tissue with its own lymphoid tissue (GIALT) (Król et al. 2020). During
smoltification the gill is remodelled far more extensively than once thought. Single-nucleus
RNA-seq resolved 20 cell clusters, including novel cell types, and showed seawater-associated
changes in mitochondrion-rich and immune cell populations (West et al. 2021). Gill health is
widely treated as a central welfare and production issue in marine finfish farming (Foyle et
al. 2020†; Robledo et al. 2020).

## 3. What the public data cover, by biological context

### 3.1 Amoebic gill disease (AGD)
AGD is caused by *Neoparamoeba* (*Paramoeba*) *perurans*. It was first described in Tasmania in
1985 and is now present in most salmon-producing countries, at sea temperatures of about
7–20 °C (as summarised by Talbot et al. 2021). Three AGD datasets have verified designs:

- **Australia: Botwright et al. 2021, GSE166760 / PRJNA701915.** Dual host–parasite RNA-seq
  of naïve gill, gill distal to lesions and lesion biopsies, plus head kidney and spleen.
  Fish came from a Tasmanian commercial hatchery (stock originally from the River Philip,
  Canada). The challenge ran at the Bribie Island Research Centre, Queensland. The authors
  report local and systemic up-regulation of defence and immune responses, and candidate
  parasite virulence genes.
- **Ireland: Talbot et al. 2021, GSE179972 / PRJNA745995.** Smolts from a west-coast Irish
  hatchery were challenged at GMIT (Galway) and sampled at 0, 4, 7, 14 and 16 days post
  inoculation (6 fish each). The authors report 19,251 DEGs over the time course, complement
  and acute-phase activation at 7 dpi, and concurrent suppression of cytokine signalling.
  They interpret this as early immune evasion by the parasite.
- **Scotland: Robledo et al. 2020, PRJNA552604.** AGD-challenged Landcatch post-smolts at the
  University of Stirling's Machrihanish facility. Resistant and susceptible fish differed
  mainly in the local gill response: red-blood-cell, immune and cell-adhesion genes, and a
  Th2/Th17 contrast.
- PRJNA509327 (a breeding-company AGD submission) attaches 36 runs to a single BioSample.
  Individual fish cannot be recovered from it.

### 3.2 Multifactorial, proliferative and complex gill disease
- **Scotland: Król et al. 2020, E-MTAB-8855 / PRJEB37113.** 44 sea-farmed fish (strain Fanad,
  one egg batch) from three Scottish Sea Farms sites (A Isle of Mull; B, C Shetland), scored
  for proliferative gill disease (PGD). Gene expression was **not** associated with PGD score
  (0 DEGs, PGD3 vs PGD1) but separated clearly by site (1,360, 708 and 240 DEGs between site
  pairs). Integration with histopathology revealed shared inflammation and tissue-repair
  programmes. Site, however, is confounded with freshwater hatchery, sampling date
  (October 2017 to March 2018) and water temperature (13.4–13.9 °C vs 5.7 °C) (§5).
- **Chile: GSE293344 / PRJNA1244153; Vidal et al. 2025.** Complex gill disease: damaged vs
  non-damaged gill tissue vs healthy controls (n = 3 each), from an open sea-cage farm in the
  Aysén Region (GEO series record, read in phase 2).
- **Canada: Emam et al. 2022.** Gill damage after environmental insults in a field setting.
  This study used a 44K microarray, not RNA-seq, so it is outside the RNA-seq inventory.

### 3.3 Viral infection and immune stimulation
- **Scotland (rearing history): Lorgen-Ritchie et al. 2024, PRJNA852873.** Post-smolts from a
  commercial Scottish supplier, reared in freshwater RAS or in an open loch, injected with
  poly I:C (a viral mimic) or control two weeks after seawater transfer at Machrihanish. The
  paper states the accession (University of Aberdeen copy, read in phase 2). It also states
  three tanks per freshwater origin, so tanks are nested in rearing origin.
- **Australia (pilchard orthomyxovirus).** Samsing et al. 2020 profiled head kidney and liver
  of post-smolts challenged with POMV in Tasmania (PRJNA659597, not gill). A gill POMV
  time course exists as PRJNA814764. Its record names no location, and its link to the same
  trial is unconfirmed **[VERIFY]**.
- **ISAV: PRJNA517818.** Infectious salmon anaemia virus challenge with two fish sources and
  isolates named CA/NS and CA/NL. Fish location is not recorded.

### 3.4 Smoltification, photoperiod and seawater transfer
- **Norway: Iversen et al. 2020, 2021; E-MTAB-8276 / PRJEB34224.** Tromsø Aquaculture Research
  Station, Aquagen strain. Photoperiod history (short-day exposure followed by continuous
  light) is required for a cohort of gill genes to be induced. It also reprograms the gill's
  transcriptional response to a 24 h seawater challenge. West et al. 2021 reuse these bulk
  data and add single-nucleus data (GSE166686, PRJNA701613; see §7).
- **Chile-based group: Valenzuela-Muñoz et al. 2022, PRJNA761374.** Gradual salinity change vs
  salinity shock. The gill samples' treatment labels are not in the SRA records.
- **USA: PRJNA816922.** Stock from the USDA National Cold Water Marine Aquaculture Center
  (BioSample record). Freshwater vs seawater crossed with an acute handling stressor.
  Publication: Monette & Velotta 2022 (J Exp Biol), linked through the BioProject title and
  the Dryad record; the seawater exposure was a 24 h tolerance test.
- **Canada: PRJNA1116796; Culbert et al. 2025.** LaHave River stock. Gill filaments of
  freshwater- and seawater-acclimated fish, cultured for 24 h with stress-axis peptides
  (urocortin-3, CRF-a) or vehicle.

### 3.5 Other environmental and husbandry contrasts
Heatwave and hypoxia × infection (PRJNA1234164, Norway); LPS × chronic or acute stress in fry
(PRJEB25636); dietary additive × acute stress (PRJNA782179); farmed vs wild fish
(PRJNA1252754). The remaining projects are population-scale gill panels with no design
metadata (PRJEB47441, 2,805 libraries; PRJEB66191, 703 libraries) and multi-tissue
reference panels.

## 4. Geographic coverage, weighted by evidence

Of the 38 gill projects, the stock origin or study site of only **9** is stated in primary text
or in an explicit repository field naming a facility or stock (rubric criterion C02 ≥ 2). For
another **8**, only a country appears in a repository geo field. **21** have no usable
geographic evidence (`results/tables/screening_scores.tsv`). Submitter institutions were
never used as evidence of origin. For example, several Chilean and Tasmanian submissions remain
"Unknown" because nothing in the record says where the fish were reared.

The verifiable regions are Norway, Scotland, Ireland, Australia (Tasmanian stock), Canada, the
USA and, from secondary evidence only, Chile. Every region is represented by a different study,
laboratory, stock and biological model. Region and study are therefore **perfectly
confounded** across datasets (§5).

## 5. Comparing across studies: methods and pitfalls

**Meta-analysis options.** Combining p-values or effect sizes across independent RNA-seq studies
can raise power when the studies test the same contrast (Rau et al. 2014; Keel &
Lindholm-Perry 2022). When contrasts differ, the defensible alternative is to derive results
within each study and then compare them, for example as pathway-level directions.

**Batch effects and confounding.** Technical batch effects are pervasive and can masquerade as
biology (Leek et al. 2010; Yu et al. 2024). Batch-correction methods such as ComBat-seq (Zhang
et al. 2020) assume batch is not aliased with the biological factor. When groups are
unbalanced across batches, "correcting" can exaggerate confidence in group differences
(Nygaard et al. 2016). In the public salmon gill data, *region = study*. Including study as a
covariate removes any regional signal, and omitting it leaves region inseparable from
laboratory, stock, disease model, stage and sequencing. Either way, a geographic effect
**cannot be identified across studies**. Methods that detect batch effects automatically
(Sprang et al. 2022) cannot resolve this aliasing.

**The within-study route.** A location effect is estimable only where one design samples
several sites. In the inventory this is E-MTAB-8855 (named sites), PRJEB122990 (sites
anonymised as "X" and "Y") and, as environment or origin contrasts, PRJNA852873 (RAS vs loch),
PRJNA1252754 (farmed vs wild) and PRJNA517818 (fish source A vs B). Even in E-MTAB-8855, "site"
bundles hatchery, season and temperature. It estimates a composite farm effect, not geography
per se.

## 6. Reference genome and annotation compatibility

Most of the original analyses used ICSASG_v2 (GCF_000233375.1; Lien et al. 2016): Król,
Talbot, Botwright and Robledo. Lorgen-Ritchie et al. used Ssal_v3.1 (GCA_905237065.2, per
the paper's methods). Gene models and identifiers differ between assemblies and annotation
releases (O'Leary et al. 2016), so published gene lists cannot be merged directly. This
project therefore re-quantifies the raw reads of every analysed dataset against a single
reference: the current RefSeq *S. salar* transcriptome, quantified with Salmon (Patro et al.
2017). The salmonid whole-genome duplication (Lien et al. 2016) leaves many ohnologue pairs.
This complicates both read assignment and orthology-based pathway mapping, because two salmon
genes often map to one human gene.

## 7. Technical heterogeneity and metadata problems found in the records

| Issue | Example | Consequence |
|---|---|---|
| Library strandedness differs | unstranded NEBNext (Talbot); reverse-stranded counting (Botwright) | quantification settings must be inferred per dataset |
| Read layout/length | 2 × 50 bp (E-MTAB-8855, PRJEB122990), 1 × 101 bp (PRJEB34224, PRJNA816922), 2 × 150 bp (most) | sensitivity differs; not mergeable at count level |
| Sequencing depth | ~4 M (PRJNA816922) to ~415 M pairs (GSE166760 lesions) | depth must be harmonised (D-008) |
| Sample type | whole second gill arch (Talbot), filament (Król), 2 mm biopsy (Botwright), gill arch (PRJEB122990) | cellular composition differs |
| Dual RNA-seq lesion libraries | GSE166760 lesions contain parasite reads | lower host fraction; lesions not comparable with whole gill |
| Single-nucleus data labelled bulk | PRJNA701613 (GSE166686) recorded as bulk `TRANSCRIPTOMIC` | would contaminate a bulk meta-analysis if taken at face value |
| Labels missing from SRA | GSE179972 runs have no time-point labels | recovered by exact read-count match to the paper's Table S1 |
| Derived runs labelled as samples | GSE166760 "gill AGD lesion" runs absent from the paper's library table | excluded to avoid pseudo-replication |
| Disease name in a non-gill sample | "amoebic gill disease" on head kidney and spleen | naive text search would misclassify tissues |
| Anonymised sites | PRJEB122990 sites "X", "Y" | location contrast cannot be mapped to geography |
| One BioSample for many runs | PRJNA509327 (36 runs) | individual-level design unrecoverable |

## 8. Implications for this project

1. **Within-study analyses are feasible** for eight eligible datasets with stated geography
   (rubric C02 ≥ 2). They span six regions verified in primary text or explicit repository
   fields (Norway, Scotland, Ireland, Australian stock, USA, Canada), plus Chile from
   secondary evidence. Four more eligible datasets have weaker attribution (a repository
   country field, or the team's internal notes only, which are not in this repository).
2. **A controlled location contrast exists in essentially one dataset** (E-MTAB-8855), and
   even there it is confounded with hatchery, season and temperature.
3. **Cross-region statements can only be qualitative.** The most defensible synthesis compares
   the *direction* of pathway responses to similar biological challenges (for example AGD in
   Ireland, Australia and Scotland) after uniform reprocessing. It does not test for a
   regional effect.

## References

Verification: ✓ DOI matches the PMC record (checked 2026-10-28); † not verifiable in this
session.

- ✓ Botwright NA, Mohamed AR, Slinger J, Lima PC, Wynne JW. Host-parasite interaction of Atlantic salmon (*Salmo salar*) and the ectoparasite *Neoparamoeba perurans* in amoebic gill disease. *Front Immunol.* 2021;12:672700. doi:10.3389/fimmu.2021.672700. PMCID PMC8202022.
- ✓ Emam M, Caballero-Solares A, Xue X, Umasuthan N, Milligan B, Taylor RG, Balder R, Rise ML. Gill and liver transcript expression changes associated with gill damage in Atlantic salmon (*Salmo salar*). *Front Immunol.* 2022;13:806484. doi:10.3389/fimmu.2022.806484. PMCID PMC8996064.
- † Foyle KL, Hess S, Powell MD, Herbert NA. What is gill health and what is its role in marine finfish aquaculture in the face of a changing climate? *Front Mar Sci.* 2020;7:400. doi:10.3389/fmars.2020.00400.
- ✓ Iversen M, et al. RNA profiling identifies novel, photoperiod-history dependent markers associated with enhanced saltwater performance in juvenile Atlantic salmon. *PLoS One.* 2020;15:e0227496. doi:10.1371/journal.pone.0227496. PMCID PMC7141700.
- ✓ Iversen M, et al. Photoperiod-dependent developmental reprogramming of the transcriptional response to seawater entry in Atlantic salmon (*Salmo salar*). *G3.* 2021;11:jkab072. doi:10.1093/g3journal/jkab072. PMCID PMC8049429.
- ✓ Keel BN, Lindholm-Perry AK. Recent developments and future directions in meta-analysis of differential gene expression in livestock RNA-Seq. *Front Genet.* 2022;13:983043. doi:10.3389/fgene.2022.983043. PMCID PMC9527320.
- ✓ Król E, Noguera P, Shaw S, Costelloe E, Gajardo K, Valdenegro V, Bickerdike R, Douglas A, Martin SAM. Integration of transcriptome, gross morphology and histopathology in the gill of sea farmed Atlantic salmon (*Salmo salar*): lessons from multi-site sampling. *Front Genet.* 2020;11:610. doi:10.3389/fgene.2020.00610. PMCID PMC7316992.
- ✓ Leek JT, et al. Tackling the widespread and critical impact of batch effects in high-throughput data. *Nat Rev Genet.* 2010;11:733–739. doi:10.1038/nrg2825. PMCID PMC3880143.
- ✓ Lien S, et al. The Atlantic salmon genome provides insights into rediploidization. *Nature.* 2016;533:200–205. doi:10.1038/nature17164. PMCID PMC8127823.
- † Lorgen-Ritchie M, Chalmers L, Clarkson M, Taylor JF, MacKenzie S, Migaud H, Martin SAM. Impact of freshwater rearing history on Atlantic salmon gill response to viral stimulation post seawater transfer. *Fish Shellfish Immunol.* 2024;150:109653. doi:10.1016/j.fsi.2024.109653.
- ✓ Nygaard V, Rødland EA, Hovig E. Methods that remove batch effects while retaining group differences may lead to exaggerated confidence in downstream analyses. *Biostatistics.* 2016;17:29–39. doi:10.1093/biostatistics/kxv027. PMCID PMC4679072.
- ✓ O'Leary NA, et al. Reference sequence (RefSeq) database at NCBI: current status, taxonomic expansion, and functional annotation. *Nucleic Acids Res.* 2016;44:D733–D745. doi:10.1093/nar/gkv1189. PMCID PMC4702849.
- ✓ Patro R, Duggal G, Love MI, Irizarry RA, Kingsford C. Salmon provides fast and bias-aware quantification of transcript expression. *Nat Methods.* 2017;14:417–419. doi:10.1038/nmeth.4197. PMCID PMC5600148.
- ✓ Rau A, Marot G, Jaffrézic F. Differential meta-analysis of RNA-seq data from multiple studies. *BMC Bioinformatics.* 2014;15:91. doi:10.1186/1471-2105-15-91. PMCID PMC4021464.
- ✓ Robledo D, Hamilton A, Gutiérrez AP, Bron JE, Houston RD. Characterising the mechanisms underlying genetic resistance to amoebic gill disease in Atlantic salmon using RNA sequencing. *BMC Genomics.* 2020;21:271. doi:10.1186/s12864-020-6694-x. PMCID PMC7106639.
- ✓ Samsing F, Alexandre P, Rigby M, Taylor RS, Chong R, Wynne JW. Transcriptome response of Atlantic salmon (*Salmo salar*) to a new piscine orthomyxovirus. *Pathogens.* 2020;9:807. doi:10.3390/pathogens9100807. PMCID PMC7600774.
- ✓ Sprang M, Andrade-Navarro MA, Fontaine JF. Batch effect detection and correction in RNA-seq data using machine-learning-based automated assessment of quality. *BMC Bioinformatics.* 2022;23:279. doi:10.1186/s12859-022-04775-y. PMCID PMC9284682.
- ✓ Talbot A, Gargan L, Moran G, Prudent L, O'Connor I, Mirimin L, Carlsson J, MacCarthy E. Investigation of the transcriptomic response in Atlantic salmon (*Salmo salar*) gill exposed to *Paramoeba perurans* during early onset of disease. *Sci Rep.* 2021;11:20682. doi:10.1038/s41598-021-99996-1. PMCID PMC8526816.
- ✓ Valenzuela-Muñoz V, Gallardo-Escárate C, Benavente BP, Valenzuela-Miranda D, Núñez-Acuña G, Escobar-Sepulveda H, Váldes JA. Whole-genome transcript expression profiling reveals novel insights into transposon genes and non-coding RNAs during Atlantic salmon seawater adaptation. *Biology (Basel).* 2022;11:1. doi:10.3390/biology11010001. PMCID PMC8772943.
- ✓ West AC, et al. Immunologic profiling of the Atlantic salmon gill by single nuclei transcriptomics. *Front Immunol.* 2021;12:669889. doi:10.3389/fimmu.2021.669889. PMCID PMC8129531.
- ✓ Yu Y, Mai Y, Zheng Y, Shi L. Assessing and mitigating batch effects in large-scale omics studies. *Genome Biol.* 2024;25:254. doi:10.1186/s13059-024-03401-9. PMCID PMC11447944. (The team proposal cites this title as Yu, Fuscoe & Zhao, *Brief Bioinform* 25:bbae394; no such record was found. Please correct the proposal's reference.)
- ✓ Zhang Y, Parmigiani G, Johnson WE. ComBat-seq: batch effect adjustment for RNA-seq count data. *NAR Genom Bioinform.* 2020;2:lqaa078. doi:10.1093/nargab/lqaa078. PMCID PMC7518324.
