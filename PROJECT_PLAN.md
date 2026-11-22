# Project plan

> AI-assisted document (see DECISIONS.md D-007). Scientific claims are limited to what the
> recorded evidence supports.

**Working title:** Comparative feasibility analysis of public Atlantic salmon (*Salmo salar*)
gill RNA-seq datasets across aquaculture regions.

## Objective
Find out whether public gill RNA-seq data can support (a) reproducible within-study analyses
and (b) carefully controlled comparisons across regions, without mistaking study, laboratory,
disease, developmental-stage or sequencing effects for geography.

## Guiding principle
Region is a property of a *study design*, not of a sample. A regional effect can only be
estimated when location varies *within* a design while the other factors are held constant.
Across independent studies, region is usually perfectly confounded with study, so
cross-region work is limited to qualitative, pathway-level synthesis of results that were
first derived within each study.

## Phases and outputs

| Phase | Output (path) | Status |
|---|---|---|
| 1 Audit & setup | `DECISIONS.md`, `TASKS.md`, `envs/`, project structure | done |
| 2 Discovery | SRA snapshot extract `data/metadata/sra_snapshot/`; candidate inventory `data/curated/` | in progress |
| 3 Verification | Catalogue with evidence levels; literature review `docs/literature_review.md` | planned |
| 4 Screening | Rubric `config/screening_rubric.yaml`; scores; inclusion/exclusion log; shortlist | planned |
| 5 Pipeline | `workflow/Snakefile`, `src/sgr`, `R/`; tests in `tests/` | planned |
| 6 Analysis | QC, quantification and DE for shortlisted datasets; confounding analysis | planned |
| 7 Synthesis | Pathway-level cross-study comparison; figures and tables in `results/` | planned |
| 8 Reporting | Feasibility manuscript, methods & limitations, README, handoff | planned |

## Analysis strategy
1. **Inventory** every *S. salar* RNA-seq run in SRA. Keep gill and gill-derived samples, and
   standardise their metadata to a controlled vocabulary.
2. **Screen** datasets with a transparent, code-implemented rubric. Assign each dataset a
   comparability class:
   - *C1* — within-study contrast of location or site exists, with other factors held constant;
   - *C2* — suitable for within-study differential expression;
   - *C3* — descriptive or qualitative use only;
   - *X* — excluded.
3. **Process** shortlisted datasets with one uniform workflow: SRA (AWS mirror) → fastp →
   Salmon against the RefSeq transcriptome → tximport gene counts. Run QC throughout.
4. **Analyse each study separately** with DESeq2, using the contrasts the authors designed,
   plus site contrasts where they exist. Use apeglm shrinkage and BH-FDR.
5. **Compare across studies at the pathway level**: map genes to human orthologs, run fgsea
   on Hallmark and GO-BP gene sets, then compare normalised enrichment-score directions
   between studies. Treat this as qualitative and hypothesis-generating.
6. **Diagnose confounding explicitly**: tabulate region × study × condition × stage ×
   platform, and use PCA of a combined matrix *only* to show that study effects dominate.
   Do not batch-correct across studies when region and study are aliased.

## Phase 2 (from 2026-11-13)

Phase 1 answered the brief: the public record supports within-study reanalysis and
descriptive cross-study comparisons, and it does not support regional inference. Phase 2
goes deeper on what the same data can still show. Each analysis is specified in
`DECISIONS.md` before it is run (D-020).

| Extension | Question | Decision |
|---|---|---|
| Record verification | Do GEO, ENA, ArrayExpress and the papers confirm the labels and the [VERIFY] items? | D-021 |
| Ninth dataset | Does a third AGD study, with a severity gradient, support the lesion signature? | D-022 |
| Genetic provenance and identity | Is region also aliased with genetic lineage? Are "same fish" labels true? | D-023 |
| Ss4R ohnologues | Do duplicated genes respond alike, and are copy-specific responses reproducible? | D-024 |
| Variance components and power | How many sites and fish would a regional study need? | D-025 |
| Lesion signature | Does a local gill-lesion programme replicate across diseases and regions? | D-026 |

All six were run; the outcomes are in D-027 (records), D-028 (genotypes) and
`docs/phase2_report.md`.

## Out of scope / requires authorisation
Merging to the default branch, journal submission, creating new repositories, paid compute,
and changing the cloud environment's network settings.
