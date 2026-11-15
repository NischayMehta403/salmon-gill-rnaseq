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

3. Pre-specified theme pairs (config/synthesis.yaml, D-011): the same statistics for the
   pairs of contrasts that ask a similar biological question in two regions, plus the
   pathways significant in both. Where a pair lists marker genes, their DE statistics are
   reported for both contrasts.

Usage: cross_study_synthesis.py --results results --curation config/dataset_curation.yaml
         --analyses config/analyses --synthesis config/synthesis.yaml --outdir results/synthesis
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


def load_fgsea(results: Path, collection: str = HALLMARK, datasets: set[str] | None = None) -> pd.DataFrame:
    """fgsea results of the main analyses. Sensitivity analyses (config/sensitivity/) also
    write to results/enrichment/, so `datasets` restricts the synthesis to the main ones;
    otherwise near-duplicate variants of one study would enter the cross-study background."""
    rows = []
    for f in sorted(results.glob(f"enrichment/*/fgsea_*__{collection}.tsv.gz")):
        if datasets is not None and f.parent.name not in datasets:
            continue
        d = pd.read_csv(f, sep="\t")
        d["dataset"] = f.parent.name
        rows.append(d)
    if not rows:
        return pd.DataFrame()
    out = pd.concat(rows, ignore_index=True)
    out["contrast_id"] = out["dataset"] + ":" + out["contrast"]
    out["pathway"] = out["pathway"].str.replace("HALLMARK_", "", regex=False)
    return out


def pair_stats(nes: pd.DataFrame, padj: pd.DataFrame, a: str, b: str, alpha: float = 0.05) -> dict:
    both = nes[[a, b]].dropna()
    rho, p = spearmanr(both[a], both[b]) if len(both) > 3 else (np.nan, np.nan)
    sig = (padj[a] < alpha) & (padj[b] < alpha)
    agree = np.sign(nes.loc[sig, a]) == np.sign(nes.loc[sig, b])
    return {"contrast_a": a, "contrast_b": b, "same_dataset": a.split(":")[0] == b.split(":")[0],
            "pathways_compared": len(both), "spearman_rho_nes": rho, "spearman_p": p,
            "pathways_sig_in_both": int(sig.sum()), "sig_same_direction": int(agree.sum()),
            "sig_opposite_direction": int((~agree).sum()),
            "shared_same_direction": ";".join(sorted(agree[agree].index)),
            "shared_opposite_direction": ";".join(sorted(agree[~agree].index))}


def concordance(fg: pd.DataFrame, alpha: float = 0.05) -> pd.DataFrame:
    nes = fg.pivot_table(index="pathway", columns="contrast_id", values="NES")
    padj = fg.pivot_table(index="pathway", columns="contrast_id", values="padj")
    return pd.DataFrame([pair_stats(nes, padj, a, b, alpha) for a, b in itertools.combinations(nes.columns, 2)])


def theme_pairs(fg: pd.DataFrame, pairs: list[dict], alpha: float = 0.05) -> pd.DataFrame:
    nes = fg.pivot_table(index="pathway", columns="contrast_id", values="NES")
    padj = fg.pivot_table(index="pathway", columns="contrast_id", values="padj")
    rows = []
    for tp in pairs:
        if tp["a"] in nes and tp["b"] in nes:
            rows.append({"theme": tp["theme"], **pair_stats(nes, padj, tp["a"], tp["b"], alpha),
                         "rationale": tp.get("rationale", "")})
        else:
            rows.append({"theme": tp["theme"], "contrast_a": tp["a"], "contrast_b": tp["b"],
                         "rationale": "not available: one or both contrasts have no results yet"})
    return pd.DataFrame(rows)


def benchmark(themes: pd.DataFrame, conc: pd.DataFrame) -> pd.DataFrame:
    """Rank each theme pair's NES correlation among all cross-study pairs of contrasts.
    Hallmark gene sets share genes, so pathway NES values are not independent and the
    Spearman p-value is optimistic. The rank against the observed cross-study pairs is the
    descriptive reference: a pair that asks the same question should correlate more than
    unrelated pairs."""
    themes = themes.copy()
    if "spearman_rho_nes" not in themes or conc.empty:
        return themes
    cross = conc.loc[~conc.same_dataset.astype(bool), "spearman_rho_nes"].dropna()
    themes["cross_study_pairs"] = len(cross)
    themes["cross_study_pairs_rho_ge"] = [int((cross >= r - 1e-12).sum()) if pd.notna(r) else pd.NA
                                          for r in themes.spearman_rho_nes]
    return themes


def _hallmark(results: Path, contrast_id: str, root: str = "enrichment",
              collection: str = HALLMARK) -> pd.DataFrame | None:
    ds, ct = contrast_id.split(":")
    f = results / root / ds / f"fgsea_{ct}__{collection}.tsv.gz"
    return pd.read_csv(f, sep="\t").set_index("pathway") if f.exists() else None


def variant_pairs(results: Path, variants: list[dict], alpha: float = 0.05) -> pd.DataFrame:
    """Theme-pair statistics recomputed with sensitivity variants (another contrast of the same
    study, a sensitivity analysis, or the mean-collapse enrichment), to show how much a
    theme pair's agreement depends on analysis choices."""
    rows = []
    for v in variants:
        a, b = (_hallmark(results, v[k], v.get("root", "enrichment")) for k in ("a", "b"))
        if a is None or b is None:
            continue
        nes = pd.DataFrame({v["a"]: a.NES, v["b"]: b.NES})
        padj = pd.DataFrame({v["a"]: a.padj, v["b"]: b.padj})
        st = pair_stats(nes, padj, v["a"], v["b"], alpha)
        rows.append({"theme": v["theme"], "variant": v["variant"], "root": v.get("root", "enrichment"),
                     **{k: st[k] for k in ("contrast_a", "contrast_b", "pathways_compared", "spearman_rho_nes",
                                           "pathways_sig_in_both", "sig_same_direction", "sig_opposite_direction")}})
    return pd.DataFrame(rows)


def theme_markers(results: Path, pairs: list[dict], products: pd.Series) -> pd.DataFrame:
    """DE statistics of marker genes (exact RefSeq product names, `marker_products` in a theme
    pair) in both contrasts of the pair, so a known biological response can be checked gene
    by gene in each region."""
    rows = []
    for tp in pairs:
        genes = products[products.isin(tp.get("marker_products") or [])]
        for side in ("a", "b"):
            ds, ct = tp[side].split(":")
            f = results / "de" / ds / f"de_{ct}.tsv.gz"
            if genes.empty or not f.exists():
                continue
            de = pd.read_csv(f, sep="\t").set_index("gene_id")
            for g, prod in genes.items():
                if g in de.index:
                    rows.append({"theme": tp["theme"], "contrast": tp[side], "gene_id": g, "product": prod,
                                 "baseMean": de.at[g, "baseMean"], "log2FC_mle": de.at[g, "log2FC_mle"],
                                 "padj": de.at[g, "padj"]})
    return pd.DataFrame(rows)


def _span(values: pd.Series) -> str:
    v = sorted({int(float(x)) for x in values.dropna()})
    return "" if not v else str(v[0]) if len(v) == 1 else f"{v[0]}-{v[-1]}"


def analysed_sheet(spec: dict) -> pd.DataFrame:
    """The sample sheet minus the samples the spec excludes."""
    sheet = pd.read_csv(spec["sample_sheet"], sep="\t", dtype=str)
    return sheet[~sheet.sample_id.isin(spec.get("exclude_samples") or [])]


def design_table(curation: dict, analyses: dict) -> pd.DataFrame:
    rows = []
    for aid, spec in analyses.items():
        cur = curation[spec["bioproject"]]
        geo = cur.get("geography", {}) or {}
        sheet = analysed_sheet(spec)
        rows.append({"dataset": aid, "bioproject": spec["bioproject"], "region": cur.get("region"),
                     "theme": cur.get("theme"), "stock": geo.get("stock"), "site": geo.get("site"),
                     "stage": cur.get("stage"), "layout": "; ".join(sorted(set(sheet.layout))),
                     "read_length_total_bp": _span(sheet.read_length), "n_samples": len(sheet),
                     "n_excluded": len(spec.get("exclude_samples") or []), "design": spec["design"]})
    return pd.DataFrame(rows)


def aliasing(samples: pd.DataFrame) -> dict:
    """Sample-level rank check. With one row per sample, does adding region indicators to a
    model that already has study indicators add any column? It does only if region varies
    within at least one study."""
    study = pd.get_dummies(samples["dataset"]).astype(float).to_numpy()
    region = pd.get_dummies(samples["region"]).astype(float).to_numpy()
    r_study = np.linalg.matrix_rank(study)
    r_both = np.linalg.matrix_rank(np.hstack([study, region]))
    within = samples.groupby("dataset").region.nunique()
    return {"samples": int(len(samples)), "datasets": int(samples.dataset.nunique()),
            "regions": int(samples.region.nunique()),
            "rank_study_only": int(r_study), "rank_study_plus_region": int(r_both),
            "region_estimable_given_study": bool(r_both > r_study),
            "datasets_with_more_than_one_region": sorted(within[within > 1].index),
            "note": "Region is constant within every dataset, so each region indicator is a sum of "
                    "study indicators: no region effect can be separated from study."
                    if r_both == r_study else "Region varies within at least one dataset."}


def sample_regions(design: pd.DataFrame, analyses: dict) -> pd.DataFrame:
    rows = []
    for _, d in design.iterrows():
        sheet = analysed_sheet(analyses[d.dataset])
        rows.append(pd.DataFrame({"dataset": d.dataset, "sample_id": sheet.sample_id, "region": d.region}))
    return pd.concat(rows, ignore_index=True)


def merged_pca(results: Path, analyses: dict, condition_cols: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    """PCA of log-CPM on genes kept in every dataset. "Condition" is the combination of a
    dataset's non-blocking design factors, so R2 for condition is measured within study."""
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
            cond = "_".join(str(sheet.at[s, f]) for f in condition_cols[aid])
            meta.append({"sample": f"{aid}|{s}", "dataset": aid, "condition": f"{aid}:{cond}"})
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
    ap.add_argument("--synthesis", type=Path, default=Path("config/synthesis.yaml"))
    ap.add_argument("--tx2gene", type=Path, default=Path("data/reference/Salmo_salar_refseq_rna.tx2gene.tsv.gz"))
    ap.add_argument("--outdir", type=Path, default=Path("results/synthesis"))
    args = ap.parse_args(argv)
    args.outdir.mkdir(parents=True, exist_ok=True)
    synth = yaml.safe_load(open(args.synthesis))
    alpha = float(synth.get("alpha", 0.05))
    curation = yaml.safe_load(open(args.curation))
    # Only the datasets listed in the synthesis settings enter the synthesis. A dataset can be
    # analysed without joining it (PRJNA552604, DECISIONS.md D-022).
    members = {d["id"] for d in synth["datasets"]}
    analyses = {}
    for p in sorted(args.analyses.glob("*.yaml")):
        s = yaml.safe_load(open(p))
        if s["id"] in members:
            analyses[s["id"]] = s
    design = design_table(curation, analyses)
    design.to_csv(args.outdir / "design_by_dataset.tsv", sep="\t", index=False)
    (args.outdir / "region_study_aliasing.json").write_text(
        json.dumps(aliasing(sample_regions(design, analyses)), indent=1))

    fg = load_fgsea(args.results, synth.get("collection", HALLMARK), set(analyses))
    if not fg.empty:
        fg.to_csv(args.outdir / "hallmark_fgsea_all_contrasts.tsv", sep="\t", index=False)
        fg.pivot_table(index="pathway", columns="contrast_id", values="NES").to_csv(
            args.outdir / "hallmark_nes_matrix.tsv", sep="\t")
        conc = concordance(fg, alpha)
        conc.to_csv(args.outdir / "hallmark_contrast_concordance.tsv", sep="\t", index=False)
        benchmark(theme_pairs(fg, synth.get("theme_pairs", []), alpha), conc).to_csv(
            args.outdir / "theme_pairs.tsv", sep="\t", index=False)
    variants = variant_pairs(args.results, synth.get("theme_pair_variants", []), alpha)
    if not variants.empty:
        variants.to_csv(args.outdir / "theme_pair_robustness.tsv", sep="\t", index=False)
    products = pd.read_csv(args.tx2gene, sep="\t", usecols=["gene_id", "product"]).groupby("gene_id")["product"].first()
    with_markers = synth.get("theme_pairs", []) + [v for v in synth.get("theme_pair_variants", [])
                                                   if v.get("marker_products")]
    markers = theme_markers(args.results, with_markers, products)
    if not markers.empty:
        markers.drop_duplicates(["contrast", "gene_id"]).to_csv(args.outdir / "theme_marker_genes.tsv",
                                                                sep="\t", index=False)

    blocks = set(synth.get("blocking_factors", []))
    condition_cols = {aid: [f for f in s["factors"] if f not in blocks] for aid, s in analyses.items()}
    pcs, var = merged_pca(args.results, analyses, condition_cols)
    if not pcs.empty:
        pcs.to_csv(args.outdir / "merged_pca_samples.tsv", sep="\t", index=False)
        var.to_csv(args.outdir / "merged_pca_variance_partition.tsv", sep="\t", index=False)
    print(f"design rows: {len(design)}; fgsea rows: {len(fg)}; merged PCA samples: {len(pcs)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
