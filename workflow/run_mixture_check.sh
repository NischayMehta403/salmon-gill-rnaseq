#!/usr/bin/env bash
# Deep genotypes for the unresolved PRJNA552604 pair (DECISIONS.md D-029).
#
# Rebuilds the genotype reference of D-023 (one transcript per gene plus NC_001960.1), with
# the transcripts that carry the committed candidate sites as targets, aligns the first 6 M
# spots of five runs, counts alleles at the candidate sites and fits the mixture test.
# Needs the RefSeq transcript FASTA of the pinned BLAST snapshot (Snakemake rule
# reference_transcriptome, or python -m sgr.blastdb) in work/reference/.
#
# Usage: BIO=<dir of fastq-dump, fastp> GENO=<dir of bwa-mem2, samtools, bcftools>
#          PY=<python of sgr-py> [THREADS=4] workflow/run_mixture_check.sh
set -euo pipefail
cd "$(dirname "$0")/.."
BIO=${BIO:-} ; GENO=${GENO:-} ; PY=${PY:-python} ; THREADS=${THREADS:-4}
G="${GENO:+$GENO/}"
W=work/mixture
REF=$W/ref/one_per_gene.fa
MITO_FA=work/reference/ncbi/NC_001960.1.fa
SPOTS=6000000
RUNS=(SRR9642658 SRR9642629 SRR9642652 SRR15110213 SRR15110214)
mkdir -p $W/ref $W/counts $W/logs work/reference/ncbi results/genotype/mixture

[[ -s work/reference/Salmo_salar_refseq_rna.tx2gene.tsv ]] || \
  gzip -dc data/reference/Salmo_salar_refseq_rna.tx2gene.tsv.gz > work/reference/Salmo_salar_refseq_rna.tx2gene.tsv
[[ -s $MITO_FA ]] || curl -sS --fail --retry 4 -o $MITO_FA \
  "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_001960.1&rettype=fasta&retmode=text"
if [[ ! -s $W/ref/reference.json ]]; then
  PYTHONPATH=src "$PY" -m sgr.genotype reference --tx2gene work/reference/Salmo_salar_refseq_rna.tx2gene.tsv \
    --fasta work/reference/Salmo_salar_refseq_rna.fa --mito $MITO_FA \
    --targets-from-sites results/genotype/candidate_sites.tsv.gz --out-dir $W/ref
fi
[[ -s $REF.bwt.2bit.64 ]] || "${G}bwa-mem2" index $REF > $W/logs/index.log 2>&1
[[ -s $REF.fai ]] || "${G}samtools" faidx $REF
if [[ ! -s $W/sites.pos.tsv.gz.tbi ]]; then
  zcat results/genotype/candidate_sites.tsv.gz | cut -f1,2 | "${G}bgzip" -c > $W/sites.pos.tsv.gz
  "${G}tabix" -f -s1 -b2 -e2 $W/sites.pos.tsv.gz
fi

for run in "${RUNS[@]}"; do
  [[ -s $W/counts/$run.stats.tsv ]] && continue
  workflow/scripts/genotype_run.sh --run "$run" --layout PAIRED --spots $SPOTS --ref $REF \
    --regions $W/ref/regions.bed --tmp "work/tmp/mix_$run" --threads "$THREADS" --bio "$BIO" \
    --geno "$GENO" --out $W/counts --sites $W/sites.pos.tsv.gz > "$W/logs/$run.log" 2>&1
done
"$PY" -c "import glob, pandas as pd
pd.concat(pd.read_csv(f, sep='\t') for f in sorted(glob.glob('$W/counts/*.stats.tsv'))).to_csv(
    'results/genotype/mixture/run_stats.tsv', sep='\t', index=False)"

PYTHONPATH=src "$PY" -m sgr.mixture --sites results/genotype/candidate_sites.tsv.gz \
  --site-table results/genotype/sites.tsv.gz --counts-dir $W/counts \
  --calibration SRR9642658 SRR9642652 \
  --pair "PRJNA552604 F468G-F558G" SRR9642658 SRR9642629 \
  --pair "PRJNA552604 F468G-F493G (different fish)" SRR9642658 SRR9642652 \
  --pair "GSE179972 d00_F4-d00_F5 (duplicate)" SRR15110213 SRR15110214 \
  --out-dir results/genotype/mixture
