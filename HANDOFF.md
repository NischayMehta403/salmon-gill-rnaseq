# Handoff

> For whoever continues this project, whether a person or a new AI session. Last updated:
> 2026-10-29. Read this with `TASKS.md` (what is done) and `DECISIONS.md` (why).
> `COMPLETION_REPORT.md` summarises the whole project.

## 1. Where things stand

Everything below is done and committed. Nothing is running.

- **Discovery and screening.**
  - Discovery: 38 gill BioProjects in the SRA snapshot.
  - Screening: rubric, catalogue, log, shortlist and figures 1–4.
  - Literature review: 28 of 32 references verified.
- **Reprocessing of 8 datasets.** Seven main datasets (188 runs, 184 analysed), plus
  PRJNA1116796 from Canada (48 runs), added later as an exploratory extension (D-019).
  - QC, tissue-identity and library-profile checks.
  - Within-study DE and enrichment.
  - Replication checks and nine sensitivity analyses.
  - Outputs: `results/qc/`, `results/de/`, `results/enrichment/`, `results/reports/`.
- **Cross-study synthesis.**
  - Aliasing check, merged PCA, theme pairs and their robustness, seawater marker genes:
    `results/synthesis/`.
  - Figures 5–10.
- **Reports.**
  - `docs/feasibility_report.md`: full draft with results, discussion and conclusions.
  - Screening, methods and limitations, compute and provenance reports.
- **Tests.** 51 unit tests, a BLAST round-trip test and a synthetic end-to-end test. All pass
  when the tool paths are set (README step 3).
- **Headline findings.**
  - Region is not estimable.
  - Four GSE179972 "gill" runs are liver (D-013).
  - PRJNA816922 is a 3'-end library (D-015).
  - The three theme pairs give agreement (gill damage), day-dependent agreement (seawater)
    and strong disagreement (AGD). See `docs/feasibility_report.md` §3.6.
  - The Canadian seawater gills lack the ionocyte switch seen in the USA and Norway. Only
    lower interferon and allograft-rejection signatures and higher mTORC1 signalling are
    shared by all three seawater datasets.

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

## 3. Open verification items ([VERIFY])

These need access this session did not have: NCBI and EBI web pages, or paywalled papers.
Most important first:

| Item | Where it matters | How to check |
|---|---|---|
| PRJNA852873 region ("Scotland" from team notes only) | rearing-environment dataset; region label in all figures | Methods of Lorgen-Ritchie et al. 2024 (Fish Shellfish Immunol 150:109653) |
| GSE293344 ↔ PRJNA1244153 link; Aysén Region site; publication status | Chile is represented only by this dataset | GEO record GSE293344 |
| PRJNA816922 publication (Monette & Velotta 2022?) and duration of seawater exposure | USA half of the seawater theme pair | Dryad doi:10.5061/dryad.c2fqz61b3 and the paper |
| Sample labels recovered from SRA attributes or by read-count matching | all analysed datasets | GEO series matrices and the ArrayExpress SDRF (E-MTAB-8855, E-MTAB-8276) |
| Is S44 the site C library that Król et al. 2020 removed? | E-MTAB-8855 sensitivity analysis (D-016) | the paper's supplementary data or the authors |
| PRJNA816922 library protocol (3'-end by read positions; D-015) | count model of the USA dataset | the paper's methods |
| GSE166686 ↔ PRJNA701613 (single-nucleus data) | qualitative reference only | GEO record |
| Remaining [VERIFY] notes in `config/dataset_curation.yaml` (20 entries) | catalogue fields | as noted in each entry |

To open those pages from a cloud session, the repository owner can add these hosts to the
environment's allowed network domains (claude.ai environment settings → Network access):

- `*.ncbi.nlm.nih.gov`: GEO, BioProject, PMC, PubMed;
- `www.ebi.ac.uk`: ENA and ArrayExpress/BioStudies;
- `aura.abdn.ac.uk`: the University of Aberdeen copy of Lorgen-Ritchie et al. 2024;
- `www.omicsdi.org`: dataset summaries for GEO and ArrayExpress records.

On 2026-10-28 an attempt to read the Lorgen-Ritchie et al. 2024 methods (via `aura.abdn.ac.uk`
and `openpolar.no`) and the GEO record GSE293344 (via NCBI and OmicsDI) failed. None of those
hosts resolves from this session, so the PRJNA852873 and GSE293344 items above stay [VERIFY].
Search-engine snippets recorded earlier confirm only the PRJNA852873 study design (parr reared in
RAS or an open loch system, then moved to a common marine environment). They do not give a
location or the accession.

## 4. Decisions that need the repository owner

1. **Licence.** The repository has none. Choose one before sharing the code for reuse.
2. **Pull request.** The work is in pull request #3
   (https://github.com/NischayMehta403/Portfolio/pull/3), from branch
   `claude/ecstatic-keller-90rc1m`. It is open and nothing has been merged into the default
   branch. Merging is your decision.
3. **Scientific judgement.**
   - Should PRJNA852873 stay labelled "Scotland" until verified? It is currently marked
     [VERIFY] and kept out of any regional statement.
   - Should the eligible datasets that were not reprocessed be added? Costs are in
     `docs/compute_requirements.md` §6.
4. **Publication.** No manuscript has been submitted and no external commitment has been
   made. `docs/feasibility_report.md` is a draft for internal review.
5. **GSE179972 data-quality issue.** Four runs labelled 7 dpi gill (SRR15110223-SRR15110226)
   have a liver expression profile (DECISIONS.md D-013;
   `results/qc/GSE179972/tissue_identity.tsv`). Whether to tell the authors (Talbot et al.
   2021) or the GEO curators is your call. Nothing has been sent. The evidence table and D-013
   are written so that they can be shared as they are.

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
