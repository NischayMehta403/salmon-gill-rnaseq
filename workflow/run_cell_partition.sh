#!/usr/bin/env bash
# Cell-type partitioning of Ss4R ohnologues in the gill single-nucleus atlas GSE166686
# (DECISIONS.md D-030). Downloads the deposited count matrices and the two NCBI annotations,
# checks their MD5s, and writes results/cell_partition/. Needs the committed ohnologue and
# differential-expression results.
#
# Usage: SC=<python of the sgr-sc environment> workflow/run_cell_partition.sh
set -euo pipefail
cd "$(dirname "$0")/.."
SC=${SC:-python}
RAW=work/sc/GSE166686_raw
N=work/reference/ncbi
mkdir -p "$RAW" "$N"
get() { [[ -s "$2" ]] || curl -sS --fail --retry 4 -o "$2" "$1"; }
get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE166nnn/GSE166686/suppl/GSE166686_RAW.tar "$RAW/GSE166686_RAW.tar"
echo "1ccf293f09badee905acde92af2fe2c4  $RAW/GSE166686_RAW.tar" | md5sum -c -
[[ -s "$RAW/GSM5077822_T1-1.csv.gz" ]] || tar -xf "$RAW/GSE166686_RAW.tar" -C "$RAW"
get https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/233/375/GCF_000233375.1_ICSASG_v2/GCF_000233375.1_ICSASG_v2_genomic.gtf.gz \
  "$N/ICSASG_v2_genomic.gtf.gz"
echo "e8d067a21791c4090402b098198eae66  $N/ICSASG_v2_genomic.gtf.gz" | md5sum -c -
get https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/965/601/325/GCF_965601325.2_fSalSal1/GCF_965601325.2_fSalSal1_feature_table.txt.gz \
  "$N/fSalSal1_feature_table.txt.gz"
echo "f654626458eabf55e72052303737d6e5  $N/fSalSal1_feature_table.txt.gz" | md5sum -c -
PYTHONPATH=src "$SC" -m sgr.cell_partition --raw-dir "$RAW" --gtf "$N/ICSASG_v2_genomic.gtf.gz" \
  --feature-table "$N/fSalSal1_feature_table.txt.gz" --out-dir results/cell_partition
