"""Tissue-identity check: do the libraries labelled gill express gill genes?

For every run in a sample sheet, Salmon TPM is summed to genes, and two a priori marker
panels (config/tissue_markers.yaml) are scored: hepatocyte plasma-protein genes (liver) and
ionocyte transporters (gill). A run is flagged when the liver panel exceeds
``flag_liver_tpm`` or exceeds the run's own gill panel. Every run in the sheet is scored,
including runs an analysis spec excludes, so the evidence for an exclusion stays on record
(DECISIONS.md D-013).

The share of reads assigned to rRNA transcripts is reported too, but is not a flag. rRNA
genes are dropped before DE, so a high share lowers the effective depth.

Usage: python -m sgr.tissue_check --sample-sheet data/curated/sample_sheets/GSE179972.tsv
         --salmon-root work/salmon --out results/qc/GSE179972/tissue_identity.tsv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml


def panel_genes(t2g: pd.DataFrame, panels: dict) -> dict[str, list[str]]:
    """Gene IDs whose product name is listed in each panel. A listed name that matches no
    gene is an error, so a changed annotation cannot silently shrink a panel."""
    products = t2g.groupby("gene_id")["product"].first()
    out = {}
    for name, wanted in panels.items():
        hit = products[products.isin(wanted)]
        missing = sorted(set(wanted) - set(hit))
        if missing:
            raise ValueError(f"panel {name}: no gene with product {missing}")
        out[name] = sorted(hit.index)
    return out


def score(gene_tpm: pd.DataFrame, genes: dict[str, list[str]], flag_liver_tpm: float) -> pd.DataFrame:
    """gene_tpm: genes x samples."""
    d = pd.DataFrame({f"{p}_panel_tpm": gene_tpm.reindex(g).fillna(0).sum() for p, g in genes.items()})
    d["log2_liver_to_gill"] = np.log2((d.liver_panel_tpm + 1) / (d.gill_panel_tpm + 1))
    top = gene_tpm.idxmax()
    d["top_gene"] = top
    d["top_gene_tpm"] = [gene_tpm.at[g, s] for s, g in top.items()]
    d["flag_tissue_identity"] = (d.liver_panel_tpm > flag_liver_tpm) | (d.liver_panel_tpm > d.gill_panel_tpm)
    return d.round({"liver_panel_tpm": 1, "gill_panel_tpm": 1, "log2_liver_to_gill": 2, "top_gene_tpm": 1})


def gene_tpm_from_salmon(salmon_root: Path, runs: list[str], t2g: pd.DataFrame) -> tuple[pd.DataFrame, pd.Series]:
    """Gene-level TPM (genes x runs) and each run's share of reads assigned to rRNA."""
    tx = t2g.set_index("transcript_id")
    cols, rrna = {}, {}
    for r in runs:
        q = pd.read_csv(salmon_root / r / "quant.sf", sep="\t", usecols=["Name", "TPM", "NumReads"]).set_index("Name")
        if not q.index.isin(tx.index).all():
            raise ValueError(f"{r}: transcripts missing from tx2gene")
        cols[r] = q.TPM.groupby(tx.gene_id.reindex(q.index).values).sum()
        rrna[r] = q.NumReads[tx.molecule.reindex(q.index).eq("rRNA").to_numpy()].sum() / q.NumReads.sum()
    return pd.DataFrame(cols).fillna(0), pd.Series(rrna, name="rrna_read_share")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--sample-sheet", type=Path, required=True)
    ap.add_argument("--salmon-root", type=Path, default=Path("work/salmon"))
    ap.add_argument("--tx2gene", type=Path, default=Path("data/reference/Salmo_salar_refseq_rna.tx2gene.tsv.gz"))
    ap.add_argument("--markers", type=Path, default=Path("config/tissue_markers.yaml"))
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)
    cfg = yaml.safe_load(open(args.markers))
    t2g = pd.read_csv(args.tx2gene, sep="\t", usecols=["transcript_id", "gene_id", "product", "molecule"])
    sheet = pd.read_csv(args.sample_sheet, sep="\t", dtype=str)
    tpm, rrna = gene_tpm_from_salmon(args.salmon_root, list(sheet.run), t2g)
    d = score(tpm, panel_genes(t2g, cfg["panels"]), float(cfg["flag_liver_tpm"]))
    d["rrna_read_share"] = rrna.round(4)
    products = t2g.groupby("gene_id")["product"].first()
    d.insert(d.columns.get_loc("top_gene") + 1, "top_gene_product", products.reindex(d.top_gene).values)
    d = sheet[["sample_id", "run"]].merge(d, left_on="run", right_index=True, how="left")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    d.to_csv(args.out, sep="\t", index=False)
    print(f"{args.out}: {int(d.flag_tissue_identity.sum())} of {len(d)} runs flagged")
    return 0


if __name__ == "__main__":
    sys.exit(main())
