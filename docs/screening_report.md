# Screening report: public *Salmo salar* gill RNA-seq datasets

> AI-assisted document (DECISIONS.md D-007). Every number here is read from the committed
> tables named in each section. Rubric version 1.0; screening run 2026-10-28.

## 1. What was screened, and how

**Source.** The NCBI SRA run-metadata snapshot of 2026-10-27, read from the AWS open-data
bucket. It covers every public INSDC run, including ENA (`PRJEB…`) and ArrayExpress
submissions (`data/metadata/sra_snapshot/`; D-003). GEO, ENA and ArrayExpress web pages could
not be opened from this environment (`docs/data_access_and_provenance.md`). Links to them come
from the SRA records and from open-access full texts.

**Gill detection.** A run counts as gill only when a *tissue-describing* field records gill
(`tissue`, `organism_part`, `source_name`, `cell_type`…). A disease name such as "amoebic gill
disease" on a head-kidney sample does not count (`src/sgr/inventory.py`, tested in
`tests/test_inventory_and_maps.py`).

| Step (`data/curated/inventory/discovery_funnel.tsv`) | Runs | BioProjects |
|---|---|---|
| *S. salar* runs in the SRA snapshot | 28,299 | 379 |
| RNA-seq assay | 16,487 | 217 |
| 'gill' only outside tissue fields (excluded) | 8 | 1 |
| **Gill tissue in sample metadata** | **4,942** | **38** |

The 38 BioProjects hold 4,487 gill BioSamples (Figure 1: `results/figures/fig1_discovery_funnel.png`).

## 2. The rubric

The full rubric is in `config/screening_rubric.yaml`. It is applied by `src/sgr/screening.py`
and tested in `tests/test_screening.py`.

- **Gates (pass/fail).** G1 species · G2 gill sample · G3 bulk short-read · G4 at least 6 gill
  BioSamples · G5 raw reads public · G6 runs resolvable to biological samples.
- **Scored criteria (0–24 points).**
  - C01 sample-type clarity, C02 geographic clarity (0–3), C03 condition clarity,
    C04 stage, C05 sample size (0–3), C06 replication, C07 sequencing description,
    C08 publication link, C09 metadata completeness, C10 technical compatibility,
    C11 within-study location/environment contrast.
  - C05 and C07 are computed from the records. The others are curated per dataset in
    `config/dataset_curation.yaml` with their evidence, and are validated against the
    rubric's allowed levels.
- **Geographic evidence (C02).** The submitter's institution and the sequencing centre are
  never used as evidence of where fish came from. Levels: 3 named site or stock in the
  publication or record; 2 country stated in the publication; 1 country only in a repository
  geo field; 0 none. The catalogue reports C02 as `region_confidence` (high / medium / low /
  none).
- **Comparability classes**, assigned by ordered rules. The total score never decides
  inclusion on its own.
  - **X** excluded: species, gill or raw-data gate failed.
  - **C3** qualitative only: not bulk short-read, too few samples, runs unresolvable, or
    conditions unrecoverable.
  - **C1**: within-study DE including a location/environment/origin contrast.
  - **C2**: within-study DE.

## 3. Results

### 3.1 Gates and classes (`results/tables/screening_scores.tsv`)
- Every project passed G1, G2 and G5: all 38 have public gill reads mirrored on AWS.
- G3 failed for 2 projects: GSE166686 is single-nucleus RNA-seq although SRA labels it bulk,
  and PRJNA680991 is long-read.
- G4 failed for 8 projects (fewer than 6 gill BioSamples).
- G6 failed for 3 projects (many runs under one BioSample).

| Class | Datasets | Decision (`data/curated/inclusion_exclusion_log.tsv`) |
|---|---|---|
| C1 within-study location/environment contrast | 5 | 2 reprocessed, 3 eligible |
| C2 within-study differential expression | 17 | 6 reprocessed (one added later, D-019), 11 eligible |
| C3 qualitative only | 16 | reference / qualitative use |
| X excluded | 0 | – |

Together the 22 eligible datasets (C1 + C2) hold 860 gill BioSamples and about 1.96 TB of
raw data. Scores are shown in Figure 2 (`results/figures/fig2_screening_scores.png`).

### 3.2 Geography (Figure 3: `results/figures/fig3_geographic_evidence.png`)
- **9 of 38** projects state the fish's site, stock or country in primary text or name a
  facility or stock in the record (C02 ≥ 2).
- **8** give only a repository country field.
- **21** carry no usable geographic evidence.

| Region | Projects | high | medium | low | none |
|---|---|---|---|---|---|
| Norway | 7 | 2 | 0 | 5 | 0 |
| Scotland | 3 | 2 | 0 | 0 | 1 |
| Canada | 3 | 1 | 0 | 2 | 0 |
| Ireland | 2 | 1 | 0 | 1 | 0 |
| Australia | 1 | 1 | 0 | 0 | 0 |
| USA | 1 | 1 | 0 | 0 | 0 |
| Chile | 1 | 0 | 1 | 0 | 0 |
| Unknown | 20 | 0 | 0 | 0 | 20 |

**Two attributions were confirmed in phase 2** (D-027; the table above shows the phase-1
scores, the catalogue the current ones).
- **PRJNA852873 is Scottish.** Lorgen-Ritchie et al. 2024 state a commercial Scottish supplier
  and the Machrihanish laboratory, and give the accession. C02 rose from 0 to 3.
- **GSE293344 is Chilean (Aysén Region).** The GEO series record states the farm and region.
  C02 rose from 2 to 3.

### 3.3 Eligible datasets (classes C1 and C2)

| Dataset | BioProject | Class | Score /24 | Region (evidence) | Gill samples | Theme | Reprocessed |
|---|---|---|---|---|---|---|---|
| E-MTAB-8855 | PRJEB37113 | C1 | 22 | Scotland (high) | 44 | multifactorial / complex gill disease | yes |
| PRJNA852873 | PRJNA852873 | C1 | 18 | Scotland (none) | 24 | infection / immune stimulation | yes |
| PRJNA517818 | PRJNA517818 | C1 | 17 | Unknown (none) | 34 | infection / immune stimulation | no |
| PRJEB122990 | PRJEB122990 | C1 | 17 | Unknown (none) | 48 | smoltification / seawater | no |
| PRJNA1252754 | PRJNA1252754 | C1 | 13 | Unknown (none) | 18 | environment / husbandry | no |
| E-MTAB-8276 | PRJEB34224 | C2 | 19 | Norway (high) | 167 | smoltification / seawater | yes |
| GSE166760 | PRJNA701915 | C2 | 19 | Australia (high) | 14 | amoebic gill disease | yes |
| GSE179972 | PRJNA745995 | C2 | 19 | Ireland (high) | 30 | amoebic gill disease | yes |
| PRJNA816922 | PRJNA816922 | C2 | 19 | USA (high) | 35 | smoltification / seawater | yes |
| PRJNA552604 | PRJNA552604 | C2 | 18 | Scotland (high) | 23 | amoebic gill disease | no |
| PRJNA1116796 | PRJNA1116796 | C2 | 18 | Canada (high) | 48 | smoltification / seawater | yes, later (D-019) |
| PRJNA780199 | PRJNA780199 | C2 | 17 | Norway (low) | 24 | infection / immune stimulation | no |
| PRJEB25636 | PRJEB25636 | C2 | 16 | Unknown (none) | 48 | infection / immune stimulation | no |
| PRJEB47409 | PRJEB47409 | C2 | 16 | Unknown (none) | 12 | reference / population panel | no |
| PRJNA814764 | PRJNA814764 | C2 | 15 | Unknown (none) | 12 | infection / immune stimulation | no |
| PRJNA1234164 | PRJNA1234164 | C2 | 15 | Norway (low) | 116 | environment / husbandry | no |
| GSE293344 | PRJNA1244153 | C2 | 15 | Chile (medium) | 9 | multifactorial / complex gill disease | yes |
| PRJNA552428 | PRJNA552428 | C2 | 14 | Unknown (none) | 32 | infection / immune stimulation | no |
| PRJEB45301 | PRJEB45301 | C2 | 14 | Unknown (none) | 48 | smoltification / seawater | no |
| PRJNA1245613 | PRJNA1245613 | C2 | 14 | Norway (low) | 44 | infection / immune stimulation | no |
| PRJNA670709 | PRJNA670709 | C2 | 13 | Unknown (none) | 12 | smoltification / seawater | no |
| PRJNA782179 | PRJNA782179 | C2 | 12 | Unknown (none) | 18 | environment / husbandry | no |

Region confidence follows C02: high = named site/stock; medium = country in text (or a GEO
record seen only second-hand); low = repository country field; none = no evidence.

### 3.4 Qualitative-only datasets (class C3)

| Dataset | BioProject | Gill samples | Why qualitative only | Context |
|---|---|---|---|---|
| GSE166686 | PRJNA701613 | 8 | G3 (not bulk short-read) | single-nucleus RNA-seq of gill through smoltification and 24 h seawater (labelled bulk TRANSCRIPTOMIC in SRA) |
| PRJNA1178875 | PRJNA1178875 | 62 | C03 = 0 (conditions not recoverable) | pre-smolt gills from several breeding companies and years (2014, 2021, 2022); condition not recorded |
| PRJNA1277115 | PRJNA1277115 | 12 | C03 = 0 (conditions not recoverable) | adult gills (12; with head kidney); no design factor in record |
| PRJNA761374 | PRJNA761374 | 6 | C03 = 0 (conditions not recoverable) | seawater adaptation (gradual salinity vs salinity shock); gill, intestine, head kidney |
| PRJNA1004542 | PRJNA1004542 | 6 | C03 = 0 (conditions not recoverable) | parr gill (6), strain Fanad; no design factor |
| PRJNA802646 | PRJNA802646 | 2 | G4 (< 6 gill samples) | large vs small smolts (6 runs from 2 BioSamples) |
| PRJEB66191 | PRJEB66191 | 703 | C03 = 0 (conditions not recoverable) | population-scale gill RNA-seq (703 fish); no design attributes beyond country and a single date |
| PRJNA359635 | PRJNA359635 | 4 | G4 (< 6 gill samples) | multi-tissue panel; gill from male/female fish in fresh- and saltwater (sample names) |
| PRJNA509327 | PRJNA509327 | 1 | G4 (< 6 gill samples); G6 (runs not resolvable to samples) | amoebic gill disease (AGD); breeding-company submission |
| PRJEB47441 | PRJEB47441 | 2805 | C03 = 0 (conditions not recoverable) | population-scale gill RNA-seq (2,805 gill libraries + fin clips); no design attributes in the record |
| E-MTAB-12723 | PRJEB60388 | 6 | C03 = 0 (conditions not recoverable) | healthy smolt gill filament (paired with olfactory rosette) |
| PRJNA72713 | PRJNA72713 | 1 | G4 (< 6 gill samples); G6 (runs not resolvable to samples) | multi-tissue reference transcriptome panel (one gill library) |
| PRJNA765183 | PRJNA765183 | 3 | G4 (< 6 gill samples) | multi-tissue (gill, spleen, head kidney; 3 gill libraries) |
| PRJNA472087 | PRJNA472087 | 4 | G4 (< 6 gill samples) | gill, head kidney and liver (4 gill libraries, MiSeq) |
| PRJNA260929 | PRJNA260929 | 1 | G4 (< 6 gill samples); G6 (runs not resolvable to samples) | multi-tissue panel (MiSeq; one gill BioSample sequenced twice) |
| PRJNA680991 | PRJNA680991 | 3 | G3 (not bulk short-read); G4 (< 6 gill samples) | long-read (PacBio Sequel) plus short-read transcript annotation, few gill samples |

The two population-scale panels (PRJEB47441, 2,805 libraries; PRJEB66191, 703 libraries)
hold most of the public gill data by volume. Their records carry no design factors, so they
cannot support a contrast. They could serve as references for baseline gill expression once
their publications are identified.

## 4. Datasets selected for reprocessing

Seven datasets (188 samples) were reprocessed from raw reads. They were chosen to cover as
many regions with high or medium geographic evidence as possible, and to form pairs that ask
similar biological questions in different regions:

| Theme | Region A | Region B |
|---|---|---|
| Amoebic gill disease | Ireland: GSE179972 (challenge time course, 30) | Australia: GSE166760 (lesion vs distal vs naive, 11) |
| Multifactorial / complex gill disease | Scotland: E-MTAB-8855 (3 farms × PGD score, 44) | Chile: GSE293344 (damaged vs non-damaged vs healthy, 9) |
| Seawater exposure of smolts | USA: PRJNA816922 (FW/SW × stress, 35) | Norway: E-MTAB-8276 SP->LL arm (FW vs 24 h SW, 35; D-010) |
| Rearing environment | Scotland: PRJNA852873 (RAS vs loch × poly I:C, 24) | – |

**Added later (exploratory; D-019).** PRJNA1116796 (Canada; FW/SW juveniles, gill samples
treated ex vivo with vehicle or peptides; 48 runs) was reprocessed after the seven-dataset
results were complete. It adds a region and a third freshwater/seawater contrast.

**Not reprocessed (eligible, documented for follow-up).**
- PRJNA552604 (Scotland, AGD resistance; 23).
- The Norwegian sets with country-only evidence: PRJNA780199, PRJNA1234164, PRJNA1245613.
- Three more C1 sets whose sites are anonymised or unnamed: PRJNA517818, PRJEB122990,
  PRJNA1252754.

These were left out only for compute reasons. Section 6 of `docs/compute_requirements.md`
lists what they would cost.

**Found after screening, during reprocessing.** Two properties of the selected datasets
could not be seen from the metadata:
- Four GSE179972 runs labelled 7 dpi gill have a liver expression profile. They are excluded,
  so 184 of the 188 reprocessed samples are analysed (D-013).
- PRJNA816922 is a 3'-end library and is counted without a length offset (D-015).

Neither changes a screening class. Both checks (`src/sgr/tissue_check.py`,
`src/sgr/position_bias.py`) are cheap, and should be run on any dataset before it is
analysed.

## 5. Limitations of the screening

- **Single snapshot.** Projects released after 2026-10-27, or not yet mirrored, are missed.
- **Detection depends on metadata.** A gill sample whose tissue field is empty or misspelt is
  missed. Sample names are used only when no tissue field exists. Eight runs that mention gill
  only in non-tissue fields were excluded on purpose.
- **Single curator.** The judged criteria were scored by one curator, an AI assistant, from
  records and open full texts. They have not been double-scored by a person. Every judgment is
  recorded with its evidence in `config/dataset_curation.yaml`; the open points are listed in
  `HANDOFF.md` §3.
- **Pages opened late.** GEO, ENA and ArrayExpress pages could be opened only in phase 2. They
  confirmed the records of the reprocessed datasets (D-027). For the others, publications were
  found through PMC open access and PubMed links, so a paper that cites a dataset without a
  database link may have been missed (C08 = 0 does not mean no paper exists).
- **Region is not geography.** Even C02 = 3 records where the fish were reared or sampled. It
  says nothing about the genetic origin of the stock, which often crosses borders (for
  example, GSE166760's Tasmanian stock was imported from Canada).

## 6. Reproducing the screening

```bash
PYTHONPATH=src python -m sgr.inventory --sra-parquet data/metadata/sra_snapshot/salmo_salar_sra_runs.parquet --out-dir data/curated/inventory
```

```bash
PYTHONPATH=src python -m sgr.screening --projects data/curated/inventory/gill_candidate_projects.tsv --curation config/dataset_curation.yaml --rubric config/screening_rubric.yaml --catalogue data/curated/dataset_catalogue.tsv --scores results/tables/screening_scores.tsv --log data/curated/inclusion_exclusion_log.tsv --shortlist results/tables/shortlist.tsv
```

```bash
PYTHONPATH=src python -m sgr.figures
```
