# Completion report

> Close-out of the brief *Comparative feasibility analysis of public Atlantic salmon gill
> RNA-seq datasets across aquaculture regions*, written on 2026-10-29 for the repository
> owner. AI-assisted (Claude Code; `DECISIONS.md` D-007) and not peer reviewed. Every number
> below comes from a committed file named next to it. This is a summary; the details are in
> the linked files.

**Bottom line.** The public record cannot support a regional comparison of Atlantic salmon
gill transcriptomes. Every dataset comes from a single region, so region cannot be separated
from study. The data do support within-study reanalysis and descriptive cross-study
comparisons, and both were done for eight datasets.

The work is on branch `claude/ecstatic-keller-90rc1m`, in pull request #3
(https://github.com/NischayMehta403/Portfolio/pull/3). The pull request is open, and nothing
has been merged into the default branch.

## 1. What was completed

| Item | Where |
|---|---|
| Inventory of every *S. salar* gill RNA-seq run in the NCBI SRA metadata snapshot of 2026-10-27 (45.0 M runs scanned; 38 BioProjects and 4,942 runs found) | `data/metadata/sra_snapshot/`, `data/curated/inventory/` |
| Literature review; 28 of 32 references verified against PMC records | `docs/literature_review.md`, `docs/references_verification.tsv` |
| Screening rubric (6 gates, 11 scored criteria, comparability classes), catalogue, inclusion/exclusion log and shortlist | `config/screening_rubric.yaml`, `data/curated/dataset_catalogue.tsv`, `data/curated/inclusion_exclusion_log.tsv`, `results/tables/shortlist.tsv`, `docs/screening_report.md` |
| Snakemake pipeline with exact environment locks | `workflow/`, `src/sgr/`, `envs/` |
| Reprocessing of 8 datasets (236 runs), with read QC, tissue-identity and library-profile checks | `results/qc/`, `results/tables/dataset_summary.tsv` |
| Within-study differential expression (24 main contrasts) and pathway enrichment, with a report per dataset | `results/de/`, `results/enrichment/`, `results/reports/` |
| Replication checks against published results | `results/tables/replication_checks.tsv` |
| Nine sensitivity analyses | `config/sensitivity/`, `results/de/<dataset>_<variant>/`, `results/enrichment_mean_collapse/`, `results/qc/subsampling_sensitivity/`, `DECISIONS.md` D-012, D-013, D-015 to D-018 |
| Cross-study synthesis: aliasing check, merged PCA, theme pairs and their robustness, seawater marker genes | `results/synthesis/` |
| Figures 1–10, each with its data table | `results/figures/` |
| Feasibility report (manuscript-style draft) | `docs/feasibility_report.md` |
| Methods and limitations, compute requirements, data access and provenance | `docs/methods_and_limitations.md`, `docs/compute_requirements.md`, `docs/data_access_and_provenance.md` |
| Decision log (D-001 to D-019), task list, handoff notes | `DECISIONS.md`, `TASKS.md`, `HANDOFF.md` |
| 53 automated tests | `tests/` |

## 2. Datasets and their suitability

**Screening** (`docs/screening_report.md`). All 38 projects passed the species, gill and
data-availability gates, and each was assigned one comparability class:

- 5 have a within-study location or environment contrast (C1);
- 17 support within-study differential expression only (C2);
- 16 are fit for qualitative use only (C3).

The 22 eligible datasets (C1 and C2) hold 860 gill BioSamples. 21 of the 38 projects carry no
usable geographic information. Only E-MTAB-8855 contrasts named locations within one study.

**What "verified" means here.** For the eight reprocessed datasets:

- every run was downloaded from the public SRA bucket and quantified;
- every design label comes from an SRA attribute or a published table, matched by exact read
  count where needed;
- every run was screened for tissue identity, and one run per dataset for its library profile.

GEO, ENA and ArrayExpress pages could not be opened from this session. Items that depend on
them are marked [VERIFY] (`HANDOFF.md` §3).

| Dataset | Region (evidence, 0–3) | Runs analysed | Design | Suitability and caveats |
|---|---|---|---|---|
| E-MTAB-8855 | Scotland (3) | 44 of 44 | `~ pgd + site` | The only study with named locations: three farms. Site is bundled with hatchery, sampling date and water temperature. Outlier S44 is tested in D-016. |
| PRJNA852873 | Scotland [VERIFY] (0) | 24 of 24 | `~ tank + group` | Rearing system (RAS vs loch) with a poly I:C challenge. The region comes from team notes only, so the dataset is kept out of regional statements. |
| GSE179972 | Ireland (3) | 26 of 30 | `~ dpi` | AGD time course with day-0 controls only. Four 7-dpi runs labelled gill are liver and were excluded (D-013). |
| GSE166760 | Australia (3) | 11 of 11 | `~ group` | AGD lesion and distal biopsies against naive fish. 3–4 fish per group. |
| PRJNA1244153 | Chile (2) | 9 of 9 | `~ group` | Complex gill disease: damaged and non-damaged tissue against healthy controls. 3 fish per group, and 34–65% of reads are rRNA. The link to GSE293344 and the site are [VERIFY]. |
| PRJNA816922 | USA (3) | 35 of 35 | `~ group` | Seawater vs fresh water, with or without a handling stressor. 3'-end library, counted without the length offset (D-015). The duration of seawater exposure is not recorded. |
| E-MTAB-8276 | Norway (3) | 35 of 35 | `~ day + salinity` | 24 h seawater challenge on three sampling days, SP→LL photoperiod arm only (D-010). The response depends on the day. |
| PRJNA1116796 | Canada (3) | 16 of 48 (all 48 in the peptide analysis) | `~ salinity` | Exploratory: added after the main results were seen (D-019). Fresh water vs seawater juveniles, gill samples treated ex vivo. No publication was found. |

Per-dataset QC values (depth, mapping rate, rRNA share, strandedness) are in
`results/tables/dataset_summary.tsv`. Every analysed dataset passed the read-level QC flags.

## 3. Analyses and environments

**Steps** (full methods in `docs/methods_and_limitations.md`):

1. **Reads.** First 6 M spots per run (D-008), trimmed with fastp.
2. **Quantification.** Salmon against 96,661 RefSeq *S. salar* transcripts, extracted from
   the pinned BLAST snapshot `2026-10-22-01-05-01`.
3. **Differential expression.** tximport, then DESeq2 with each study's own design: Wald
   tests, BH adjustment and apeglm shrinkage.
4. **Enrichment.** fgsea on MSigDB v7.5.1 Hallmark, GO:BP and Reactome sets. Salmon genes
   reach human gene sets through DIAMOND orthologues: 34,336 salmon genes map to 13,345 human
   genes (`results/tables/orthology_summary.json`).
5. **Checks.** Tissue identity from a priori liver and gill marker panels (D-013), and
   library profile from read positions (D-015).
6. **Replication.** Published results were recomputed at the authors' own thresholds.
7. **Cross-study synthesis.** A region/study rank check, then a merged PCA. Finally,
   Hallmark NES concordance for three theme pairs fixed in advance (D-011), each ranked
   against all 248 cross-study pairs of contrasts.

**Environments.** There are four conda environments, each with an exact lock file in
`envs/lock/`:

| Environment | Main contents |
|---|---|
| `sgr-py` | Python 3.12.16, pandas 3.1.0, pyarrow 25.0.0, matplotlib 3.11.2, pytest 9.1.1 |
| `sgr-bio` | Snakemake 9.27.1, sra-tools 3.4.1, fastp 1.4.0, Salmon 2.8.0, DIAMOND 2.2.8, BLAST 2.17.0 |
| `sgr-r` | R 4.5.3, tximport 1.38.2, DESeq2 1.50.2, apeglm 1.32.0, fgsea 1.36.2 |
| `sgr-gs` | R 4.4.3 and msigdbr 7.5.1, used only to export the MSigDB v7.5.1 gene sets |

Everything ran in this session's container: 4 vCPU, 15 GB RAM. The main run took 10.2 h for
the seven main datasets, plus 2 h 24 min for the Canadian dataset
(`docs/compute_requirements.md` §3). No paid compute was provisioned.

## 4. Tests and validation

**Software tests.** On 2026-10-29, `pytest -q` with the tool paths set (README step 3) gave
`53 passed in 74.86s`. The 53 tests sit in 7 files:

- unit tests of discovery, screening, the reference build, sample maps, the checks, the
  synthesis and the figures;
- a BLAST database round-trip test;
- a synthetic end-to-end run. It puts simulated reads through the real Salmon, DESeq2 and
  fgsea steps and checks that planted differential expression is recovered.

**Scientific validation** (`results/tables/replication_checks.tsv`; feasibility report §3.4
and §3.7):

| Check | Result |
|---|---|
| GSE179972, 4 dpi vs 0 dpi (Talbot et al. 2021) | 5,159 DEGs, against 4,838 published |
| E-MTAB-8855, site contrasts (Król et al. 2020) | 719, 288 and 117 DEGs, against 1,360, 708 and 240. Same order, about half the counts |
| E-MTAB-8855, PGD 3 vs PGD 1 | 0 DEGs, against 0 published |
| Depth cap, 6 M spots vs full depth on one run | log-CPM r = 0.991; 20% of genes with ≥ 10 reads lost |
| Ohnologue collapse, mean vs max-\|stat\| | Hallmark NES ρ 0.89–0.98 over 24 contrasts |

## 5. Findings and limitations

**Findings** (`docs/feasibility_report.md`):

1. **Region is not estimable.**
   - Adding region to study leaves the design rank unchanged: 8 with or without region, on
     200 samples (`results/synthesis/region_study_aliasing.json`).
   - Study explains 84–98% of the variance of each of the first five principal components of
     the merged data. The 3'-end library alone defines the first.
2. **Reprocessing works.** Published within-study results were reproduced where they were
   comparable. The seawater switch in gill ionocyte genes was recovered in the USA and
   Norway.
3. **The metadata hid two data problems.**
   - Four GSE179972 runs labelled gill are liver transcriptomes (D-013).
   - PRJNA816922 is a 3'-end library (D-015).
4. **The three theme pairs fixed in advance give mixed, descriptive answers.**
   - **Gill damage, Scotland and Chile:** agreement (ρ = 0.54, rank 7 of 248).
   - **Seawater, USA and Norway:** moderate agreement that depends on the sampling day
     (ρ = 0.34, or 0.06–0.67 for single days).
   - **AGD, Ireland and Australia:** strong disagreement (ρ = −0.77, all 19 jointly
     significant pathways in opposite directions). This is consistent with differences in
     study design, which cannot be separated from geography.
5. **The Canadian seawater fish lack the ionocyte switch** (exploratory). The only pathway
   shifts shared by all three seawater datasets are lower interferon and allograft-rejection
   signatures and higher mTORC1 signalling.

**Main limitations** (`docs/methods_and_limitations.md` §10):

- Region is aliased with study everywhere.
- Geographic evidence is weak for PRJNA852873 and Chile.
- The theme pairs are only partly matched.
- Reads were capped at 6 M spots.
- The reference has no genome decoys.
- Orthology-based enrichment misses teleost-specific genes.
- Several analyses were added after the results were seen. They are labelled as post hoc.
- The records were not verified against GEO, ENA or ArrayExpress pages.
- Curation was done by an AI assistant and has not been double-checked by a person.

## 6. Outstanding compute and access needs

**Access.** These are needed for the [VERIFY] items in `HANDOFF.md` §3. The repository owner
can allow these hosts under claude.ai environment settings → Network access:

- `*.ncbi.nlm.nih.gov`: GEO, BioProject, PMC and PubMed;
- `www.ebi.ac.uk`: ENA and ArrayExpress;
- `aura.abdn.ac.uk`: Lorgen-Ritchie et al. 2024;
- `www.omicsdi.org`: dataset summaries.

Alternatively, a person can check the items in a browser. Papers that are not open access
need library access.

**Compute.** None is needed for the current conclusions. Estimates for optional extensions
(`docs/compute_requirements.md` §4–6; *extrapolated*):

- **Full-depth quantification of the 188 main runs:** about 50 h on 4 cores, or about 13 h
  on 16 cores.
- **All 22 eligible datasets at the 6 M cap:** about 43 h on 4 cores, or about 11 h on
  16 cores with 32 GB RAM and 200 GB disk.
- **A decoy-aware Salmon index:** roughly 20–30 GB RAM to build.

## 7. How to reproduce

Run from `research/salmon-gill-rnaseq` on Linux x86-64. The canonical copy of these steps is
README §Reproducing. You need micromamba or conda. You also need access to conda-forge,
bioconda and the public AWS buckets `sra-pub-run-odp`, `sra-pub-metadata-us-east-1`,
`ncbi-blast-databases` and `pmc-oa-opendata`.

1. Create the environments:

   ```bash
   for e in sgr-py sgr-bio sgr-r sgr-gs; do micromamba create -y -n $e -f envs/lock/$e.linux-64.explicit.txt; done
   ```

   ```bash
   micromamba run -n sgr-py pip install lmdb==3.0.0
   ```

2. Write `work/local_config.yaml` with the `bin` directory of each environment (README step 2).
3. Run the tests:

   ```bash
   SGR_BIO_BIN=/path/to/envs/sgr-bio/bin SGR_R_BIN=/path/to/envs/sgr-r/bin PATH=/path/to/envs/sgr-bio/bin:$PATH PYTHONPATH=src micromamba run -n sgr-py python -m pytest -q
   ```

4. Rebuild discovery and screening: the four commands in README step 4. To reproduce this
   project exactly, keep the committed SRA parquet extract and skip the first command.
5. Run the pipeline for all eight datasets. This takes about 13 h on 4 cores, including
   the one-off reference build (`docs/compute_requirements.md` §3).

   ```bash
   SNAKEMAKE=/path/to/envs/sgr-bio/bin/snakemake workflow/run_staged.sh --local-config work/local_config.yaml
   ```

6. Run the sensitivity analyses and the tissue check, then the library profiles, then the
   synthesis, reports and figures:

   ```bash
   SNAKEMAKE=/path/to/envs/sgr-bio/bin/snakemake workflow/run_sensitivity.sh --local-config work/local_config.yaml
   ```

   ```bash
   BIO=/path/to/envs/sgr-bio/bin/ PY=/path/to/envs/sgr-py/bin/python workflow/position_bias.sh
   ```

   ```bash
   PY=/path/to/envs/sgr-py/bin/python workflow/collect_results.sh
   ```

A re-run should reproduce the committed results up to floating-point noise, unless the
pinned BLAST snapshot has been retired. In that case, follow `HANDOFF.md` §2.

## 8. Next steps

**For the repository owner** (`HANDOFF.md` §4):

1. Review pull request #3 and decide whether to merge it.
2. Resolve the [VERIFY] items, most importantly:
   - the region of PRJNA852873;
   - the link between GSE293344 and PRJNA1244153;
   - the publication behind PRJNA816922.
3. Decide whether to tell Talbot et al. or the GEO curators about the four GSE179972 liver
   runs. Nothing has been sent.
4. Choose a licence.

**Optional scientific work:**

5. Re-quantify PRJNA816922 with `--noLengthCorrection` (about 80 min), to match its 3'-end
   protocol fully.
6. Extend the reanalysis to the other eligible datasets. Candidates and costs are in
   `docs/compute_requirements.md` §6.
7. Run a full-depth quantification if low-expression genes matter.
8. Design a purpose-built multi-region study (feasibility report §4.1):
   - sites nested in regions;
   - a common stock;
   - time-matched controls;
   - one protocol;
   - complete metadata.
