# Handoff

> For whoever continues this project, whether a person or a new AI session. Last updated:
> 2026-12-03, at the end of phase 2b. Read this with `TASKS.md` (what is done) and
> `DECISIONS.md` (why). `COMPLETION_REPORT.md` summarises the whole project.

## 1. Where things stand

Everything below is done and committed. Nothing is running.

**Phase 1** (`docs/feasibility_report.md`, D-001 to D-019).
- Discovery and screening: 38 gill BioProjects in the SRA snapshot, a rubric, a catalogue
  and a shortlist.
- Eight datasets reprocessed (236 runs), with QC, tissue and library checks, within-study
  differential expression, enrichment, replication checks and sensitivity analyses.
- Cross-study synthesis: region is not estimable, because region is aliased with study.

**Phase 2** (`docs/phase2_report.md`, D-020 to D-028; analyses fixed in advance in commit
`12de167`).
- *Records.* 33 of 33 claims and 132 of 132 sample labels confirmed against GEO,
  ArrayExpress, BioProject, PubMed and the papers (D-027). Most phase-1 [VERIFY] items are
  closed.
- *Ninth dataset.* PRJNA552604 (Scotland, AGD severity) processed and reported (D-022).
- *Genotypes.* All 259 runs genotyped from the reads (D-023, outcome D-028):
  - every dataset has a lineage; the Tasmanian fish are North American, the others
    European; two of the three theme pairs cross the lineages;
  - two GSE179972 controls are one fish, and its four liver-profile runs are 4 dpi fish;
  - one Chilean fish gave a damaged and a non-damaged sample;
  - the Norwegian fish are a sibship; one PRJNA552604 pair is unresolved;
  - leaving out a copy of the duplicate changes the differential expression within the
    range seen when another control is left out, and the fold changes do not move.
- *Ss4R ohnologues* (D-024). 10,288 pairs mapped. Copy differences replicate between studies.
- *Lesion signature* (D-026). It replicates, but also in five of seven negative controls.
- *Variance and power* (D-025). A regional study needs four to six sites per region.
- *Tests.* 91 automated tests pass with the tool paths set (README step 3).

**Phase 2b** (`docs/phase2_report.md` §3.7–3.8, D-029 to D-031; specified in commit
`0905c5a` before any result).
- *Cell types.* In the GSE166686 gill atlas, the copies of 47% of 4,640 expressed Ss4R pairs
  are partitioned among cell types, and partitioned copies respond less alike in bulk tissue
  (partial ρ = 0.24). The composition test of the seawater copy differences could not be
  made: the positive control failed, because 24 h of seawater does not change the ionocyte
  share.
- *The Scottish pair.* At a post hoc depth threshold, F558G carries fish 468's genome with
  about 22% of a second fish's RNA; the pre-registered calibration of the test failed. The
  second fish is none of the other 21 sequenced fish (D-032, D-033; both controls passed).

## 2. If the cloud session was lost

`work/` holds reads, the Salmon index and per-run quantifications, and it is **not committed**.
After a container reset it is gone. To rebuild:

1. Create the environments and `work/local_config.yaml` (README §Reproducing, steps 1–2).
2. Run `workflow/run_staged.sh` (README step 5). It rebuilds the reference from the pinned
   BLAST snapshot, which takes about 15 min including the index. It then re-quantifies every
   run: about 12.5 h on 4 cores at 6 M spots for all eight datasets
   (`docs/compute_requirements.md` §3).
3. **If the BLAST snapshot `2026-10-22-01-05-01` has been retired:**
   - Pick a newer snapshot in `config/config.yaml`.
   - Compare its extraction manifest with `data/reference/Salmo_salar_refseq_rna.manifest.tsv.gz`.
     Accessions and sequence MD5s show exactly what changed.
   - Record the change in `DECISIONS.md`.

Committed results under `results/` stay valid. A re-run should reproduce them up to
floating-point noise, except where the reference changes.

## 3. Open items

Most phase-1 [VERIFY] items were closed in phase 2 (D-027). What remains:

| Item | Where it matters | How to close it |
|---|---|---|
| Library kit of PRJNA816922 (3'-end by read positions; D-015) | count model of the USA dataset | Methods of Monette & Velotta 2022; the journal host (`journals.biologists.com`) is not on the allowed list |
| PRJNA552604, F558G (D-031, D-033) | the library is fish 468's RNA with about 22% of a second fish's; that fish is none of the 21 other sequenced fish, so it is unsequenced (possibly fish 558) | only the authors (Robledo et al. 2020) can say; a clean library of fish 558 would settle it |
| Eight [VERIFY] notes on six datasets that were not reprocessed | catalogue fields only | `config/dataset_curation.yaml`, as noted in each entry |
| Three references not verified (Foyle 2020, Korotkevich fgsea preprint, Vasimuddin 2019) | citations only | `docs/references_verification.tsv` |

## 4. Decisions that need the repository owner

1. **Licence.** Chosen on 2026-12-08: MIT for the code (`LICENSE`) and CC BY 4.0 for the
   text, figures and results (`LICENSE-CONTENT.md`). The team notes and the public data are
   not covered.
2. **Pull request.** The work is in pull request #3
   (https://github.com/NischayMehta403/Portfolio/pull/3), from branch
   `claude/ecstatic-keller-90rc1m`. It is open and nothing has been merged into the default
   branch. Merging is your decision.
3. **Data-quality findings.** Nothing has been sent to anyone. Whether to tell the authors or
   the repository curators is your call. The evidence is written so that it can be shared as
   it is:
   - GSE179972 (Talbot et al. 2021): four runs labelled 7 dpi gill (SRR15110223-SRR15110226)
     are liver-profile libraries, in the authors' own count matrix too (D-013, D-027), and
     their genotypes match four 4 dpi fish (D-028). Runs SRR15110213 and SRR15110214,
     labelled as two control fish, are one fish (D-028). Evidence:
     `results/qc/GSE179972/tissue_identity.tsv`,
     `data/metadata/record_verification/GSE179972_author_counts_panels.tsv`,
     `results/genotype/flagged_pairs.tsv`.
   - PRJNA552604 (Robledo et al. 2020): the library F558G holds fish 468's genome with about
     22% of a second fish's RNA, and that fish is none of the other sequenced fish (D-028,
     D-031, D-033; `results/genotype/mixture/`).
4. **Scientific judgement.**
   - The primary GSE179972 analysis keeps both runs of the duplicated control, because the
     leave-one-out check shows a small effect. A stricter reading would drop one and re-run
     the downstream syntheses.
   - Should the eligible datasets that were not reprocessed be added? Costs are in
     `docs/compute_requirements.md` §6.
5. **Publication.** No manuscript has been submitted and no external commitment has been
   made. `docs/feasibility_report.md` and `docs/phase2_report.md` are drafts for internal
   review.

## 5. Practical notes

- **Running one dataset.**
  `workflow/run_staged.sh --local-config work/local_config.yaml <DATASET_ID>`. Dataset IDs
  are the `id:` fields in `config/analyses/` and `config/sensitivity/`.
- **Re-run triggers.** Use `--rerun-triggers mtime`, so that editing a rule's code does not
  re-quantify 188 samples. To force a re-run, delete the output.
- **Disk.** Each running quantify job holds one SRA archive (≤ 5 GB) plus about 5 GB of
  temporary FASTQ. Two jobs run at once. Larger runs are streamed (`stream_threshold_mb`).
- **Adding a dataset.**
  1. Add a sample-sheet builder in `src/sgr/samplesheets.py` that reads labels only from a
     stated source.
  2. Add an analysis spec in `config/analyses/`.
  3. Register it in `config/config.yaml`.
  4. Add the dataset to `config/synthesis.yaml` if it enters the synthesis.

## 6. Possible refinements (not needed for the current conclusions)

- **PRJNA816922 quantification.** The library is 3'-end (D-015). DE already runs without the
  length offset, but Salmon was run with its default length correction. Re-quantifying the
  35 runs with `--noLengthCorrection` (about 80 min) would make the counts fully consistent
  with the protocol. Only reads shared between genes would move.
- **Full-depth quantification.** All runs were capped at 6 M spots (D-008; depth check in
  `results/qc/subsampling_sensitivity/`). Full depth would recover about 20% more
  low-expression genes per run, at about four times the compute.
