# Atlantic salmon gill RNA-seq: cross-region feasibility study

> AI-assisted project (Claude Code), see `DECISIONS.md` D-007. The records were verified against
> GEO, ArrayExpress and PubMed in phase 2; open items are listed in `HANDOFF.md` §3. Nothing here
> has been peer reviewed.

## In plain words

### What this project is

Salmon farms are spread over many countries. Scientists often publish data from salmon gills,
the organ fish breathe with, showing which genes are switched on and how strongly. This kind
of data is called RNA-seq. The project asked whether those public datasets can be put side by
side to learn how the farming region changes the gill.

### The short answer

Not with the data that exist today. Every public study comes from a single country, so a
difference between two studies could come from the country or from the way each lab worked,
and there is no way to tell which. Two of the three country comparisons also compare the two
old families (lineages) of Atlantic salmon, European and North American, which adds a third
possible cause.

### What was done and found

The work was done in three rounds. Before each analysis, the plan and its tests were written
down and saved, so that the results could not be bent to fit.

**Round 1: the main question**
- Every public salmon gill dataset was found (38 studies) and scored, and the 8 most useful
  were processed again from the raw data.
- Region and study turned out to be tangled together, so the effect of region cannot be
  measured.
- Two hidden data problems came to light: four samples labelled "gill" are liver, and one
  dataset was made with a different lab method.

**Round 2: what the data can still show**
- Every fact used was checked against the official records: 33 of 33 facts and 132 of 132
  sample labels were right.
- The fish's DNA was read out of the gene-activity data. It shows:
  - the family (lineage) of every dataset;
  - mix-ups that no record mentions: two "different" Irish fish are one fish, and the four
    liver samples come from other Irish fish with shifted labels;
  - that the Norwegian fish are brothers and sisters.
- Salmon carry two copies of many genes, left over from a doubling of the genome in their
  distant ancestors. The two copies mostly react the same way. Where they differ, the
  difference repeats in separate studies.
- A gene pattern for gill damage appears across diseases and countries. It also appears where
  it should not, so it marks a stressed gill rather than damage itself.
- A proper regional study would need 4 to 6 farms per country, with about 6 fish each. Three
  farms are not enough, however many fish are sampled.

**Round 3: extra digging**
- A public map of single gill cells shows that in about half of the gene-copy pairs, the two
  copies work in different cell types, and that those pairs react less alike.
- One Scottish sample (F558G) is mostly RNA from another fish (fish 468), plus about a fifth
  from a third fish. That fish is none of the other fish sequenced in the study.

### Is it publishable?

Parts of it, after more work. Two papers look possible:
1. the duplicated-gene findings, which appear to be new;
2. what public data can and cannot say about regions, with the design of a proper study.

Before submission, a scientist has to check the key results and take responsibility for them,
because an AI cannot be an author. The authors of the datasets with problems should be
contacted first, and each paper needs one focused story. Nothing has been submitted or
published.

### What is still to do

- **Decisions for the owner:** whether to tell the dataset authors about the problem samples,
  and whether to merge this work into the main branch. (The licence is chosen: MIT for the
  code, CC BY 4.0 for the text, figures and results.)
- **Optional work:** re-run the Irish analysis with the duplicated fish counted once; process
  the other 13 usable public datasets (about 43 hours of computing).
- **Needs new data:** a single-cell study with more fish sampled before and after the move to
  seawater, and a properly designed study across several farms in several countries.

### Two figures

![Lineage and sample identity of every run](results/figures/fig14_genotypes.png)
*Figure 14. a–b: the fish of each dataset belong to the European or the North American
lineage. c: pairs of samples that are the same fish (right), close relatives (middle) or
unrelated (left). d: genetic distance between the studies.*

![Gene copies and gill cell types](results/figures/fig15_cell_partition.png)
*Figure 15. a: about 19,600 gill cell nuclei grouped into 23 cell types. b: the share of
ionocytes, the salt-handling cells, in each fish. c: gene copies that work in the same cells
react alike in the earlier studies. d: the seawater differences between gene copies could not
be traced to changes in cell types.*

### Words used here

- **Gill:** the organ a fish breathes with.
- **RNA-seq:** measuring which genes are switched on, and how strongly, by reading RNA.
- **Lineage:** one of the two old families of Atlantic salmon, European and North American.
- **Gene copies (ohnologues):** pairs of genes left over from a genome doubling in the
  salmon's ancestors.
- **Pre-registered:** the plan and its tests were written down and saved before the results
  were seen.

## Technical summary

**Question.** Can public *Salmo salar* gill RNA-seq data from different aquaculture regions be
compared? If so, how? This repository holds everything needed to repeat the answer:
- an inventory of every public gill RNA-seq dataset in the NCBI SRA snapshot of 2026-10-27;
- a transparent screening rubric;
- a tested pipeline that reprocesses selected datasets from raw reads;
- within-study differential expression;
- a cross-study comparison that does not mistake study effects for geography.

**Status:** phases 1, 2 and 2b complete (see `TASKS.md`). Phase 1
(`docs/feasibility_report.md`) answers the feasibility question. Phase 2
(`docs/phase2_report.md`) verifies the records, genotypes every run for lineage and sample
identity, tests whether duplicated genes respond reproducibly, tests a gill-lesion signature,
and sizes a regional study. Phase 2b (same report, §3.7–3.8) places the duplicated genes in
the cell types of a public single-nucleus gill atlas and resolves one unclear sample with deep
genotypes. Both reports are drafts for internal review. Open items and decisions for the
repository owner are in `HANDOFF.md`.

## Where to start

| You want to… | Read |
|---|---|
| Get a summary of what was done, found and left open | `COMPLETION_REPORT.md` |
| Read the main results | `docs/feasibility_report.md` (phase 1), `docs/phase2_report.md` (phases 2 and 2b) |
| Know what data exist and which are usable | `docs/screening_report.md`, `data/curated/dataset_catalogue.tsv` |
| See the background literature | `docs/literature_review.md` (references checked in `docs/references_verification.tsv`) |
| Understand the methods and their limits | `docs/methods_and_limitations.md` |
| Know where every file came from | `docs/data_access_and_provenance.md` |
| Plan compute for a re-run or an extension | `docs/compute_requirements.md` |
| Follow the reasoning behind each choice | `DECISIONS.md` |
| Pick up the work | `HANDOFF.md`, `TASKS.md` |

## Repository layout

```
config/             rubric, curation, pipeline config, one analysis spec per dataset,
                    synthesis plan, published targets
data/
  metadata/         SRA snapshot extract (S. salar), literature evidence snippets
  curated/          inventory, catalogue, inclusion/exclusion log, sample sheets, sample maps
  reference/        reference provenance: transcript manifest, transcript-to-gene table
  external/         team files from the shared Drive (logs)
docs/               reports (see above)
envs/               conda environment specs and exact lock files
src/sgr/            Python package: discovery, screening, reference, QC, figures, checks
workflow/           Snakefile, run_staged.sh, R and shell scripts for each step
tests/              unit tests and a synthetic end-to-end pipeline test
results/            committed small outputs: tables, QC, DE, enrichment, synthesis, figures
work/               large regenerable files (git-ignored): reads, index, Salmon output
```

## Reproducing the analysis

All commands are run from this directory (`research/salmon-gill-rnaseq`) on Linux x86-64.
You need [micromamba](https://mamba.readthedocs.io/) or conda, and internet access to
conda-forge/bioconda and to the public AWS buckets (`sra-pub-run-odp`,
`sra-pub-metadata-us-east-1`, `ncbi-blast-databases`, `pmc-oa-opendata`).

### 1. Create the four environments from the exact lock files

```bash
for e in sgr-py sgr-bio sgr-r sgr-gs; do micromamba create -y -n $e -f envs/lock/$e.linux-64.explicit.txt; done
```

```bash
micromamba run -n sgr-py pip install lmdb==3.0.0
```

The version-pinned specs in `envs/*.yml` are a fallback if the exact builds become
unavailable.

### 2. Tell the workflow where the tools are

Write a small `work/local_config.yaml`. The `work/` directory is git-ignored. Each entry
should point at the `bin` directory of the matching environment:

```yaml
bin:
  py: /path/to/envs/sgr-py/bin
  bio: /path/to/envs/sgr-bio/bin
  r: /path/to/envs/sgr-r/bin
  gs: /path/to/envs/sgr-gs/bin
```

### 3. Run the tests

```bash
SGR_BIO_BIN=/path/to/envs/sgr-bio/bin SGR_R_BIN=/path/to/envs/sgr-r/bin PATH=/path/to/envs/sgr-bio/bin:$PATH PYTHONPATH=src micromamba run -n sgr-py python -m pytest -q
```

The end-to-end test (`tests/test_pipeline_e2e.py`) runs the real quantification, DESeq2 and
fgsea code on simulated reads, and checks that planted differential expression is recovered.
It is skipped when `SGR_BIO_BIN` and `SGR_R_BIN` do not point at the tools.

### 4. Rebuild discovery and screening (minutes)

```bash
PYTHONPATH=src micromamba run -n sgr-py python -m sgr.sra_cloud_metadata --organism "Salmo salar" --out-parquet data/metadata/sra_snapshot/salmo_salar_sra_runs.parquet --out-manifest data/metadata/sra_snapshot/salmo_salar_sra_runs.manifest.json
```

```bash
PYTHONPATH=src micromamba run -n sgr-py python -m sgr.inventory --sra-parquet data/metadata/sra_snapshot/salmo_salar_sra_runs.parquet --out-dir data/curated/inventory
```

```bash
PYTHONPATH=src micromamba run -n sgr-py python -m sgr.screening --projects data/curated/inventory/gill_candidate_projects.tsv --curation config/dataset_curation.yaml --rubric config/screening_rubric.yaml --catalogue data/curated/dataset_catalogue.tsv --scores results/tables/screening_scores.tsv --log data/curated/inclusion_exclusion_log.tsv --shortlist results/tables/shortlist.tsv
```

```bash
PYTHONPATH=src micromamba run -n sgr-py python -m sgr.figures
```

A new SRA scan picks up the latest snapshot. To reproduce this project exactly, keep the
committed parquet extract (md5 in `docs/data_access_and_provenance.md`) and skip the first
command.

### 5. Run the pipeline (hours; see `docs/compute_requirements.md`)

```bash
SNAKEMAKE=/path/to/envs/sgr-bio/bin/snakemake workflow/run_staged.sh --local-config work/local_config.yaml
```

With no dataset named, all eight analysed datasets are run: the seven main ones, then the
exploratory PRJNA1116796. Name dataset IDs to run a subset.

Each dataset is run in turn: reference (first time only), download, fastp, Salmon,
tximport, DESeq2, orthology, then fgsea. The script is safe to re-run, because finished
steps are skipped. Outputs go to `results/qc/`, `results/de/` and `results/enrichment/`.

### 6. Checks, sensitivity analyses, synthesis and figures

Sensitivity analyses (D-012, D-013) and the tissue-identity table of every dataset:

```bash
SNAKEMAKE=/path/to/envs/sgr-bio/bin/snakemake workflow/run_sensitivity.sh --local-config work/local_config.yaml
```

Library profile (strandedness, 3'-end or full-length) of one run per dataset (D-015). This
streams 300,000 spots per dataset:

```bash
BIO=/path/to/envs/sgr-bio/bin/ PY=/path/to/envs/sgr-py/bin/python workflow/position_bias.sh
```

Cross-study synthesis, replication checks, depth check, per-dataset reports and
figures 5-10:

```bash
PY=/path/to/envs/sgr-py/bin/python workflow/collect_results.sh
```

### 7. Phase 2 (`docs/phase2_report.md`)

A fifth environment holds the genotyping and synteny tools:

```bash
micromamba create -y -n sgr-geno -f envs/lock/sgr-geno.linux-64.explicit.txt
```

Phase 2 needs NCBI and EBI hosts (`docs/data_access_and_provenance.md`, "Phase 2 sources").
Record verification, the authors' matrix and the reference release check (minutes):

```bash
PYTHONPATH=src python -m sgr.records --claims config/record_claims.yaml --projects data/curated/inventory/gill_candidate_projects.tsv --sheet-dir data/curated/sample_sheets --cache-dir work/records/cache --out-dir data/metadata/record_verification
```

```bash
PYTHONPATH=src python -m sgr.external_checks authors-matrix --feature-table work/reference/ncbi/fSalSal1_feature_table.txt.gz --tx2gene work/reference/Salmo_salar_refseq_rna.tx2gene.tsv --markers config/tissue_markers.yaml --cache-dir work/records/cache --out data/metadata/record_verification/GSE179972_author_counts_panels.tsv
```

The ninth dataset runs through step 5 (`workflow/run_staged.sh ... PRJNA552604`). Then the
ohnologues (about 15 min) and the genotypes (hours; 259 runs):

```bash
BIO=/path/to/envs/sgr-bio/bin GENO=/path/to/envs/sgr-geno/bin PY=/path/to/envs/sgr-py/bin/python workflow/run_ohnologues.sh
```

```bash
BIO=/path/to/envs/sgr-bio/bin GENO=/path/to/envs/sgr-geno/bin PY=/path/to/envs/sgr-py/bin/python JOBS=4 THREADS=1 workflow/run_genotypes.sh
```

The effect of the genotype-flagged duplicates on the differential expression (about 7 min):

```bash
R=/path/to/envs/sgr-r/bin PY=/path/to/envs/sgr-py/bin/python JOBS=4 workflow/run_duplicate_check.sh
```

The lesion signature, variance components, tank-unit check and figures 11-14 (minutes):

```bash
PYTHONPATH=src python -m sgr.lesion_signature --tx2gene work/reference/Salmo_salar_refseq_rna.tx2gene.tsv --rscript /path/to/envs/sgr-r/bin/Rscript
```

```bash
PYTHONPATH=src python -m sgr.variance_ladder
```

```bash
PYTHONPATH=src python -m sgr.tank_unit --rscript /path/to/envs/sgr-r/bin/Rscript
```

```bash
PYTHONPATH=src python -m sgr.phase2_figures
```

### 8. Phase 2b (`docs/phase2_report.md` §3.7–3.8)

A sixth environment holds the single-nucleus tools:

```bash
micromamba create -y -n sgr-sc -f envs/lock/sgr-sc.linux-64.explicit.txt
```

Cell-type partitioning of the Ss4R ohnologues in the GSE166686 gill atlas (D-030; about
10 min; downloads 32 MB of count matrices and two NCBI annotation files):

```bash
SC=/path/to/envs/sgr-sc/bin/python workflow/run_cell_partition.sh
```

Deep genotypes for the unresolved PRJNA552604 pair (D-029; about 1.5 h on 4 cores). It needs
the RefSeq transcript FASTA in `work/reference/` (README step 5 builds it):

```bash
BIO=/path/to/envs/sgr-bio/bin GENO=/path/to/envs/sgr-geno/bin PY=/path/to/envs/sgr-py/bin/python THREADS=4 workflow/run_mixture_check.sh
```

Which fish is mixed into F558G (D-032; about 1 h for 20 runs at 3 M spots, then the scoring):

```bash
BIO=/path/to/envs/sgr-bio/bin GENO=/path/to/envs/sgr-geno/bin PY=/path/to/envs/sgr-py/bin/python THREADS=4 workflow/run_mixture_source.sh
```

Figures 15–17 come from `python -m sgr.phase2_figures`, with the other phase-2 figures.

## Ground rules this project follows

- **Region is not estimable across studies.** Every dataset comes from a single region, so
  region is aliased with study (`results/synthesis/region_study_aliasing.json`). No batch
  correction is applied across studies. Cross-region comparisons are descriptive and
  pathway-level, and are limited to pairs fixed in advance (D-011).
- **Geography needs evidence.** An author's institution or a sequencing centre is never taken
  as the origin of the fish (rubric criterion C02).
- **Labels come from a stated source.** Every design label comes from a repository attribute
  or a published table, and unattributable runs are excluded with a reason.
- **Samples are checked before they are trusted.** Every run is screened for tissue identity
  (liver vs gill marker panels), and every dataset for its library profile. A run leaves an
  analysis only through a documented `exclude_samples` entry (D-013, D-015).
- **What is not committed.** No raw reads, credentials or large intermediates are committed.
  Small provenance files are (D-009).

## Licence and citation

- **Code:** MIT licence (`LICENSE`).
- **Text, figures and results:** CC BY 4.0 (`LICENSE-CONTENT.md`). Reuse them freely, with
  credit.
- **Not covered:** the team notes in `data/external/team_drive_logs/`, and the public data,
  which belong to the original studies. Cite those studies; they are listed in
  `docs/literature_review.md` and `data/curated/dataset_catalogue.tsv`.
- **How to cite this project:** see `LICENSE-CONTENT.md`.
