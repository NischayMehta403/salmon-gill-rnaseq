#!/usr/bin/env python3
"""Cross-study synthesis and confounding diagnostics.

1. Pathway-level synthesis. Hallmark fgsea results from each within-study contrast are
   combined into one matrix of normalised enrichment scores (NES) by contrast. Pairs of
   contrasts are compared by Spearman correlation of NES across pathways, and by sign
   concordance among pathways significant in both (BH padj < 0.05). This is descriptive.
   No cross-study test of a regional effect is made, because region is aliased with study.

2. Confounding diagnostics. The design table of the analysed datasets shows that region,
   study, facility, stock, disease model and sequencing set-up never vary independently,
   so a region coefficient is not estimable once study is in the model. For illustration,
   gene counts are merged on shared genes and log-CPM PCA is computed. Each principal
   component is then decomposed into the variance explained by study versus by the
   within-study condition.

Usage: cross_study_synthesis.py --results results --curation config/dataset_curation.yaml
         --analyses config/analyses --outdir results/synthesis
"""
from __future__ import annotations

import argparse
import itertools
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.stats import spearmanr

HALLMARK = "msigdb_v7.5.1_hallmark"


def load_fgsea(results: Path, collection: str = HALLMARK) -> pd.DataFrame:
    rows = []
    for f in sorted(results.glob(f"enrichment/*/fgsea_*__{collection}.tsv.gz")):
        d = pd.read_csv(f, sep="\t")
        d["dataset"] = f.parent.name
        rows.append(d)
    if not rows:
        return pd.DataFrame()
    out = pd.concat(rows, ignore_index=True)
    out["contrast_id"] = out["dataset"] + ":" + out["contrast"]
    out["pathway"] = out["pathway"].str.replace("HALLMARK_", "", regex=False)
    return out


def concordance(fg: pd.DataFrame, alpha: float = 0.05) -> pd.DataFrame:
    nes = fg.pivot_table(index="pathway", columns="contrast_id", values="NES")
    padj = fg.pivot_table(index="pathway", columns="contrast_id", values="padj")
    rows = []
    for a, b in itertools.combinations(nes.columns, 2):
        both = nes[[a, b]].dropna()
        rho, p = spearmanr(both[a], both[b]) if len(both) > 3 else (np.nan, np.nan)
        sig = (padj[a] < alpha) & (padj[b] < alpha)
        same = int((np.sign(nes.loc[sig, a]) == np.sign(nes.loc[sig, b])).sum())
        rows.append({"contrast_a": a, "contrast_b": b, "same_dataset": a.split(":")[0] == b.split(":")[0],
                     "pathways_compared": len(both), "spearman_rho_nes": rho, "spearman_p": p,
                     "pathways_sig_in_both": int(sig.sum()), "sig_same_direction": same,
                     "sig_opposite_direction": int(sig.sum()) - same})
    return pd.DataFrame(rows)


def design_table(curation: dict, analyses: dict) -> pd.DataFrame:
    rows = []
    for aid, spec in analyses.items():
        cur = curation[spec["bioproject"]]
        geo = cur.get("geography", {}) or {}
        sheet = pd.read_csv(spec["sample_sheet"], sep="\t", dtype=str)
        rows.append({"dataset": aid, "bioproject": spec["bioproject"], "region": cur.get("region"),
                     "theme": cur.get("theme"), "stock": geo.get("stock"), "site": geo.get("site"),
                     "stage": cur.get("stage"), "layout": sheet.layout.iloc[0],
                     "read_length_total_bp": sheet.read_length.iloc[0], "n_samples": len(sheet),
                     "design": spec["design"]})
    return pd.DataFrame(rows)


def aliasing(design: pd.DataFrame) -> dict:
    """Rank check: does adding region to a model that already has study add any column?"""
    study = pd.get_dummies(design["dataset"]).astype(float)
    region = pd.get_dummies(design["region"]).astype(float)
    r_study = np.linalg.matrix_rank(study.to_numpy())
    r_both = np.linalg.matrix_rank(np.hstack([study.to_numpy(), region.to_numpy()]))
    return {"datasets": int(len(design)), "regions": int(design.region.nunique()),
            "rank_study_only": int(r_study), "rank_study_plus_region": int(r_both),
            "region_estimable_given_study": bool(r_both > r_study),
            "note": "Each dataset belongs to exactly one region, so region columns are sums of "
                    "study columns: no region effect can be separated from study."}


def merged_pca(results: Path, analyses: dict, condition_col: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    mats, meta = [], []
    for aid, spec in analyses.items():
        f = results / "de" / aid / "gene_counts.tsv.gz"
        if not f.exists():
            continue
        c = pd.read_csv(f, sep="\t").set_index("gene_id")
        sheet = pd.read_csv(spec["sample_sheet"], sep="\t", dtype=str).set_index("sample_id")
        c = c[[s for s in c.columns if s in sheet.index]]
        mats.append(c.add_prefix(f"{aid}|"))
        for s in c.columns:
            meta.append({"sample": f"{aid}|{s}", "dataset": aid, "condition": f"{aid}:{sheet.at[s, condition_col[aid]]}"})
    if len(mats) < 2:
        return pd.DataFrame(), pd.DataFrame()
    m = pd.concat(mats, axis=1, join="inner").fillna(0)
    cpm = m / m.sum(axis=0) * 1e6
    logc = np.log2(cpm + 1)
    logc = logc[(cpm > 1).mean(axis=1) >= 0.5]
    top = logc.loc[logc.var(axis=1).sort_values(ascending=False).index[:2000]]
    x = (top.T - top.T.mean()).to_numpy()
    u, s, vt = np.linalg.svd(x, full_matrices=False)
    pcs = pd.DataFrame(u[:, :5] * s[:5], columns=[f"PC{i + 1}" for i in range(5)], index=top.columns)
    var = s ** 2 / np.sum(s ** 2)
    md = pd.DataFrame(meta).set_index("sample").loc[pcs.index]
    pcs = pcs.join(md)
    rows = []
    for i in range(5):
        pc = pcs[f"PC{i + 1}"]
        tot = ((pc - pc.mean()) ** 2).sum()
        between_study = (pcs.groupby("dataset")[f"PC{i + 1}"].transform("mean") - pc.mean()).pow(2).sum()
        between_cond = (pcs.groupby("condition")[f"PC{i + 1}"].transform("mean") - pc.mean()).pow(2).sum()
        rows.append({"pc": f"PC{i + 1}", "percent_variance": round(100 * var[i], 2),
                     "r2_study": round(between_study / tot, 3),
                     "r2_condition_within_study_added": round((between_cond - between_study) / tot, 3),
                     "genes_shared": int(m.shape[0]), "genes_used": int(top.shape[0])})
    return pcs.reset_index().rename(columns={"index": "sample"}), pd.DataFrame(rows)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--results", type=Path, default=Path("results"))
    ap.add_argument("--curation", type=Path, default=Path("config/dataset_curation.yaml"))
    ap.add_argument("--analyses", type=Path, default=Path("config/analyses"))
    ap.add_argument("--outdir", type=Path, default=Path("results/synthesis"))
    args = ap.parse_args(argv)
    args.outdir.mkdir(parents=True, exist_ok=True)
    curation = yaml.safe_load(open(args.curation))
    analyses = {}
    for p in sorted(args.analyses.glob("*.yaml")):
        s = yaml.safe_load(open(p))
        analyses[s["id"]] = s
    design = design_table(curation, analyses)
    design.to_csv(args.outdir / "design_by_dataset.tsv", sep="\t", index=False)
    (args.outdir / "region_study_aliasing.json").write_text(json.dumps(aliasing(design), indent=1))

    fg = load_fgsea(args.results)
    if not fg.empty:
        fg.to_csv(args.outdir / "hallmark_fgsea_all_contrasts.tsv", sep="\t", index=False)
        fg.pivot_table(index="pathway", columns="contrast_id", values="NES").to_csv(
            args.outdir / "hallmark_nes_matrix.tsv", sep="\t")
        concordance(fg).to_csv(args.outdir / "hallmark_contrast_concordance.tsv", sep="\t", index=False)

    condition_col = {aid: next(iter(s["factors"])) if len(s["factors"]) == 1 else
                     [f for f in s["factors"] if f not in ("tank", "pgd")][0] for aid, s in analyses.items()}
    pcs, var = merged_pca(args.results, analyses, condition_col)
    if not pcs.empty:
        pcs.to_csv(args.outdir / "merged_pca_samples.tsv", sep="\t", index=False)
        var.to_csv(args.outdir / "merged_pca_variance_partition.tsv", sep="\t", index=False)
    print(f"design rows: {len(design)}; fgsea rows: {len(fg)}; merged PCA samples: {len(pcs)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
