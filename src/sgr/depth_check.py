"""Depth sensitivity: compare gene-level quantification of one run at reduced depth with
the same run at full depth (DECISIONS.md D-008, D-012).

Salmon transcript read estimates are summed to genes with the project's transcript-to-gene
table, and rRNA genes are dropped as in the DE analysis. For each reduced-depth
quantification the script reports:
- genes with at least 10 reads (the DE pre-filter's count threshold);
- Pearson and Spearman correlation of log2 CPM with full depth, over genes with at least
  10 reads at full depth;
- the same correlation within quartiles of full-depth expression.

The full-depth reference was run with --gcBias --seqBias, the pipeline without them. The
benchmark showed no gene-level effect of the bias models (r 0.9713 vs 0.9714 at 2 M pairs),
so the comparison measures depth.

Usage: python -m sgr.depth_check --tx2gene data/reference/Salmo_salar_refseq_rna.tx2gene.tsv.gz
         --full work/bench/salmon_SRR15110210 --subset 6M=work/salmon/SRR15110210
         [--subset 2M=work/bench/q_sa_nobias] --out results/qc/subsampling_sensitivity/SRR15110210
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr


def gene_counts(quant_dir: Path, t2g: pd.DataFrame) -> pd.Series:
    q = pd.read_csv(quant_dir / "quant.sf", sep="\t", usecols=["Name", "NumReads"])
    m = q.merge(t2g, left_on="Name", right_on="transcript_id", how="inner")
    if len(m) != len(q):
        raise ValueError(f"{quant_dir}: {len(q) - len(m)} transcripts missing from tx2gene")
    return m[m.molecule != "rRNA"].groupby("gene_id").NumReads.sum()


def compare(full: pd.Series, sub: pd.Series, min_reads: int = 10) -> dict:
    genes = full.index.union(sub.index)
    full, sub = full.reindex(genes, fill_value=0), sub.reindex(genes, fill_value=0)
    lf = np.log2(full / full.sum() * 1e6 + 1)
    ls = np.log2(sub / sub.sum() * 1e6 + 1)
    keep = full >= min_reads
    out = {"reads_assigned_full": round(float(full.sum())), "reads_assigned_subset": round(float(sub.sum())),
           "genes_ge10_full": int(keep.sum()), "genes_ge10_subset": int((sub >= min_reads).sum()),
           "pearson_logcpm": round(pearsonr(lf[keep], ls[keep])[0], 4),
           "spearman_logcpm": round(spearmanr(lf[keep], ls[keep])[0], 4)}
    quart = pd.qcut(lf[keep], 4, labels=["Q1_low", "Q2", "Q3", "Q4_high"])
    for q in quart.cat.categories:
        idx = quart.index[quart == q]
        out[f"pearson_{q}"] = round(pearsonr(lf[idx], ls[idx])[0], 4)
    out["share_of_ge10_genes_lost"] = round(1 - ((sub >= min_reads) & keep).sum() / keep.sum(), 4)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--tx2gene", type=Path, default=Path("data/reference/Salmo_salar_refseq_rna.tx2gene.tsv.gz"))
    ap.add_argument("--full", type=Path, required=True)
    ap.add_argument("--subset", action="append", required=True, help="LABEL=quant_dir (repeatable)")
    ap.add_argument("--out", type=Path, required=True, help="output prefix")
    args = ap.parse_args(argv)
    t2g = pd.read_csv(args.tx2gene, sep="\t", usecols=["transcript_id", "gene_id", "molecule"])
    full = gene_counts(args.full, t2g)
    rows = []
    for spec in args.subset:
        label, path = spec.split("=", 1)
        meta = json.loads((Path(path) / "aux_info" / "meta_info.json").read_text())
        rows.append({"subset": label, "fragments_processed": meta.get("num_processed"),
                     "percent_mapped": round(meta.get("percent_mapped", float("nan")), 2),
                     **compare(full, gene_counts(Path(path), t2g))})
    meta_full = json.loads((args.full / "aux_info" / "meta_info.json").read_text())
    d = pd.DataFrame(rows).assign(full_fragments_processed=meta_full.get("num_processed"),
                                  full_percent_mapped=round(meta_full.get("percent_mapped", float("nan")), 2))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    d.to_csv(f"{args.out}_depth_summary.tsv", sep="\t", index=False)
    print(d.T.to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
