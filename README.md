# Atlantic salmon gill RNA-seq: cross-region feasibility study

> AI-assisted project (Claude Code), see `DECISIONS.md` D-007. The records were verified against
> GEO, ArrayExpress and PubMed in phase 2; open items are listed in `HANDOFF.md` §3. Nothing here
> has been peer reviewed.

**Question.** Can public *Salmo salar* gill RNA-seq data from different aquaculture regions be
compared? If so, how? This repository holds everything needed to repeat the answer:
- an inventory of every public gill RNA-seq dataset in the NCBI SRA snapshot of 2026-10-27;
- a transparent screening rubric;
- a tested pipeline that reprocesses selected datasets from raw reads;
- within-study differential expression;
- a cross-study comparison that does not mistake study effects for geography.

**Status:** phase 1 and phase 2 complete (see `TASKS.md`). Phase 1 (`docs/feasibility_report.md`)
answers the feasibility question. Phase 2 (`docs/phase2_report.md`) verifies the records,
genotypes every run for lineage and sample identity, tests whether duplicated genes respond
reproducibly, tests a gill-lesion signature, and sizes a regional study. Phase 2b (same report)
places the duplicated genes in the cell types of a public single-nucleus gill atlas and
resolves one unclear sample with deep genotypes. Both reports are drafts for internal review. Open items and decisions for the repository owner are in `HANDOFF.md`.

## Where to start

| You want to… | Read |
|---|---|
| Get a summary of what was done, found and left open | `COMPLETION_REPORT.md` |
| Read the main results | `docs/feasibility_report.md` (phase 1), `docs/phase2_report.md` (phase 2) |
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

- **Code.** The repository has no licence file. Choosing one is a decision for the repository
  owner, and should be made before the code is shared for reuse.
- **Data.** These are public SRA/ENA/GEO records. Cite the original studies listed in
  `docs/literature_review.md` and `data/curated/dataset_catalogue.tsv`.
