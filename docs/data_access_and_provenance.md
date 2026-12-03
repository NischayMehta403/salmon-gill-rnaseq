# Data access and provenance

> AI-assisted document (DECISIONS.md D-007). Recorded 2026-10-28.

## 1. Network conditions in the cloud session

On 2026-10-28, HTTPS from the session's container went through an egress proxy whose policy
allowed:

| Allowed (used) | Purpose |
|---|---|
| `conda.anaconda.org`, `repo.anaconda.com` | conda-forge and bioconda packages |
| `pypi.org`, `files.pythonhosted.org` | one Python package (`lmdb`) |
| `*.s3.amazonaws.com` (public NCBI open-data buckets) | SRA metadata, SRA reads, BLAST databases, PMC open-access articles |

It refused (HTTP 403 on CONNECT): `eutils.ncbi.nlm.nih.gov`, `www.ncbi.nlm.nih.gov` (GEO,
BioProject, PMC web), `ftp.ncbi.nlm.nih.gov`, `trace.ncbi.nlm.nih.gov`,
`locate.ncbi.nlm.nih.gov`, `api.ncbi.nlm.nih.gov`, `sra-download.ncbi.nlm.nih.gov`,
`www.ebi.ac.uk` (ENA, BioStudies/ArrayExpress, Europe PMC), `ftp.ebi.ac.uk`,
`ftp.sra.ebi.ac.uk`, `ftp.ensembl.org`, `rest.ensembl.org`, `www.ensembl.org`,
`hgdownload.soe.ucsc.edu`, `api.crossref.org`, `doi.org`, `cloud.r-project.org`,
`bioconductor.org`, `*.r-universe.dev`, `zenodo.org`, `figshare.com`, `salmobase.org`,
`huggingface.co` and `quay.io`. The session's web-fetch tool could not resolve
`www.ebi.ac.uk` either.

**To unlock the remaining verification steps**, the repository owner can add the NCBI and EBI
hosts above to the environment's allowed domains (claude.ai cloud environment settings →
Network access; see https://code.claude.com/docs/en/cloud-environments#network-access).
This would allow GEO and ArrayExpress records to be read directly and the NCBI FTP reference
route below to be used.

## 2. Sources actually used

| Source | Location | Version / snapshot | Provenance record |
|---|---|---|---|
| SRA run metadata | `s3://sra-pub-metadata-us-east-1/sra/metadata/` (30 parquet objects) | objects dated 2026-10-27; 44,994,852 runs scanned 2026-10-28T11:10Z | `data/metadata/sra_snapshot/salmo_salar_sra_runs.manifest.json`; extract `salmo_salar_sra_runs.parquet` (md5 `a6b477072f02e7f5de4c934a58d0e11f`) |
| SRA reads | `https://sra-pub-run-odp.s3.amazonaws.com/sra/<RUN>/<RUN>` | run files as mirrored on 2026-10-28 | per-run logs in `work/logs/` (not committed); the run list is in `data/curated/sample_sheets/` |
| *S. salar* RefSeq transcripts | `s3://ncbi-blast-databases/2026-10-22-01-05-01/refseq_rna*` (alias file created 14 Oct 2026; 85,043,807 sequences) | taxid 8030: 96,661 transcripts, 50,564 genes | `data/reference/Salmo_salar_refseq_rna.extraction.json`; manifest with every accession, length and sequence MD5: `data/reference/Salmo_salar_refseq_rna.manifest.tsv.gz`; FASTA md5 `9a96b7cee3b0166d72c8f8001386169c` |
| Human RefSeq Select (for orthology) | `s3://ncbi-blast-databases/2026-10-22-01-05-01/refseq_select_rna*` | taxid 9606: 19,484 sequences | `data/reference/human_select_rna.extraction.json`, `human_select_rna.manifest.tsv.gz` |
| Publications | `s3://pmc-oa-opendata/` (PMC Article Datasets) | article versions as listed in each evidence file | `data/metadata/literature_evidence/*.evidence.json`; `docs/references_verification.tsv` |
| Gene sets | MSigDB v7.5.1 as bundled in msigdbr 7.5.1 (conda-forge) | Hallmark 50, GO:BP 7,658, Reactome 1,615 sets | GMT md5: Hallmark `2da836c0…`, GO:BP `36b1b67b…`, Reactome `1433a2b0…` |
| Team files | archive uploaded by the repository owner (shared Drive "0 - Log") | logs dated 2026-06-14 to 2026-07-08 | `data/external/team_drive_logs/` |

### Notes on the RefSeq extraction
- The BLAST database stores identical sequences once, under several deflines. The extractor
  keeps one record per sequence: the first defline carrying taxid 8030. Accessions of
  identical copies are therefore represented by their first member. Salmon would merge
  identical sequences in any case.
- The RefSeq annotation release is not stated in the database. Phase 2 identified it by
  comparing the extracted records with the official transcript files on the NCBI FTP site
  (D-027; `data/reference/refseq_release_check.json`): 96,336 of the 96,661 records are
  identical, by accession, version and sequence, to release GCF_965601325.2-RS_2026_09 on the
  assembly fSalSal1, against 5,901 for the Ssal_v3.1 release. The 20,387 accessions of that
  release that are not in the extract are all exact sequence duplicates of extracted records.
- The decoder was validated against NCBI `blastdbcmd` (tests/test_blastdb.py and D-004).

## 3. Reproducing in an unrestricted environment (standard route)

If NCBI and EBI hosts are reachable, the simpler, standard sources are:

1. **Reference:** download from NCBI FTP the RefSeq files of the release used here,
   GCF_965601325.2 (fSalSal1): the RNA FASTA, the GTF and the genome. Build a decoy-aware
   Salmon index (transcripts plus genome decoys). Use the GTF for transcript-to-gene mapping
   instead of title parsing.
2. **Reads:** `prefetch` + `fasterq-dump` (sra-tools), or ENA FASTQ URLs from the ENA portal
   `filereport` endpoint.
3. **Metadata checks:** read GEO series (GSE166760, GSE179972, GSE166686, GSE293344) and the
   ArrayExpress SDRF for E-MTAB-8855 and E-MTAB-8276. This was done in phase 2
   (`python -m sgr.records`; `data/metadata/record_verification/`): every label recovered
   here by read-count matching or from SRA attributes was confirmed.
4. **Gene annotation for enrichment:** NCBI `gene2go` or Ensembl BioMart orthologues can
   replace the DIAMOND route (D-004, `src/sgr/orthology.py`).

The S3 route used here remains valid for as long as NCBI keeps the pinned snapshots. NCBI
retains only recent BLAST snapshots, which is why the extraction manifests are committed.

## 4. Data use and licences

- SRA/GEO/ENA data are public; reuse follows the repositories' policies and requires citing
  the original studies (see `docs/literature_review.md`).
- PMC open-access articles read here carry CC BY licences (recorded per article). Only short
  evidence snippets are stored in this repository; full texts are not redistributed.
- No raw reads, FASTQ or alignment files are committed (`.gitignore`).

## Phase 2 sources (from 2026-11-13)

The owner approved a cloud environment that can reach NCBI and EBI (D-020). Phase 2 used:

| Source | Used for | Record of what was read |
|---|---|---|
| GEO series and sample records (SOFT text) | labels, sites, links of GSE179972, GSE166760, GSE293344, GSE166686 | `data/metadata/record_verification/` |
| GEO supplementary file `GSE179972_all_counts_gill.txt.gz` | the authors' own counts (liver check) | `GSE179972_author_counts_panels.tsv` |
| ArrayExpress SDRF and IDF (BioStudies file server) | labels and design of E-MTAB-8855, E-MTAB-8276 | `label_checks.tsv`, `record_claims.tsv` |
| NCBI E-utilities (BioProject, PubMed) | titles, publication links, citations | `bioprojects.tsv`, `docs/references_verification.tsv` |
| University of Aberdeen repository (hdl:2164/23801) | Lorgen-Ritchie et al. 2024 (CC BY version of record) | `record_claims.tsv` |
| Dryad API | link of PRJNA816922 to Monette & Velotta 2022 | `record_claims.tsv` |
| NCBI FTP: GCF_965601325.2, GCF_905237065.1, GCF_011004845.1 | release check, Ss4R map, pike outgroup, mitochondrial genome NC_001960.1 | `data/reference/ncbi_files.tsv` (MD5) |
| PMC open access (AWS) | Culbert et al. 2025, Robledo et al. 2020 Additional file 3; stock origins (Kijas et al. 2018, Barria et al. 2018, Bradbury et al. 2022) | `record_claims.tsv`, `data/curated/sample_maps/`, `docs/references_verification.tsv` |
| SRA public bucket (`sra-pub-run-odp`) | reads of all 259 runs for the genotypes: the first 300 Mb (discovery panel) or 150 Mb (other runs) of each | `results/genotype/run_list.tsv`, `results/genotype/run_stats.tsv` |
| GEO supplementary file `GSE166686_RAW.tar` (MD5 1ccf293f09badee905acde92af2fe2c4) | gene × nucleus matrices of the gill atlas (phase 2b, D-030) | `results/cell_partition/summary.json` |
| NCBI FTP: GCF_000233375.1 genomic GTF (MD5 e8d067a21791c4090402b098198eae66) | names and GeneIDs of the ICSASG_v2 genes in the atlas | `workflow/run_cell_partition.sh` |
| SRA public bucket, second pass | the first 6 M spots of five runs for the mixture test, and the first 3 M spots of 20 more PRJNA552604 runs for the second-fish scoring (phase 2b, D-029, D-032) | `results/genotype/mixture/run_stats.tsv`, `candidate_run_stats.tsv` |

Full records are cached under `work/records/` and are not committed.
