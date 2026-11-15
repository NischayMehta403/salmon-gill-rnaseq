"""A gill-lesion signature and its replication in other studies (DECISIONS.md D-026).

The signature comes from one dataset (lesion against distal tissue of infected fish). It is
tested by pre-ranked enrichment in contrasts of other datasets, and by a per-fish module
score against disease severity in a third AGD dataset. Settings: config/lesion_signature.yaml.
"""
from __future__ import annotations

import argparse
import json
import logging
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

log = logging.getLogger(__name__)


def read_de(de_root: Path, key: str) -> pd.DataFrame:
    dataset, contrast = key.split(":")
    return pd.read_csv(de_root / dataset / f"de_{contrast}.tsv.gz", sep="\t").set_index("gene_id")


def signature(de: pd.DataFrame, padj: float, min_lfc: float, max_genes: int) -> pd.DataFrame:
    """Up and down sets: significant genes with a large shrunken fold change; each set keeps
    the ``max_genes`` genes with the largest |Wald statistic|."""
    sig = de[(de.padj < padj) & (de.log2FC_apeglm.abs() >= min_lfc)]
    out = []
    for name, part in (("up", sig[sig.log2FC_apeglm > 0]), ("down", sig[sig.log2FC_apeglm < 0])):
        part = part.reindex(part.stat.abs().sort_values(ascending=False).index).head(max_genes)
        out.append(pd.DataFrame({"gene_id": part.index, "set": name, "stat": part.stat.values,
                                 "log2FC_apeglm": part.log2FC_apeglm.values}))
    return pd.concat(out, ignore_index=True)


def log_cpm(counts: pd.DataFrame, prior: float = 0.5) -> pd.DataFrame:
    """log2 counts per million after median-of-ratios size factors (genes x samples)."""
    logc = np.log(counts.where(counts > 0))
    ref = logc.mean(axis=1, skipna=False)                 # genes with a zero are left out
    sf = np.exp((logc.sub(ref, axis=0)).loc[ref.notna()].median())
    # Effective library size: the size factor, scaled so that it reads as a number of counts.
    lib = sf * (counts.sum() / sf).mean()
    return np.log2((counts + prior) / (lib + 2 * prior) * 1e6)


def module_score(expr: pd.DataFrame, up: list[str], down: list[str]) -> pd.Series:
    """Mean z-score of the up set minus that of the down set, per sample."""
    z = expr.sub(expr.mean(axis=1), axis=0).div(expr.std(axis=1, ddof=1).replace(0, np.nan), axis=0)
    return z.reindex(up).mean() - z.reindex(down).mean()


def spearman_one_sided(x: np.ndarray, y: np.ndarray, expect_positive: bool) -> tuple[float, float]:
    from scipy.stats import spearmanr
    res = spearmanr(x, y, alternative="greater" if expect_positive else "less")
    return float(res.statistic), float(res.pvalue)


def verdicts(fg: pd.DataFrame, tests: pd.DataFrame, alpha: float) -> pd.DataFrame:
    """One row per contrast: both enrichment scores, and whether the signature replicates
    (up set enriched upwards and down set downwards, both significant), reverses or neither."""
    wide = fg.pivot(index="contrast", columns="set", values=["NES", "pval", "padj_all", "size"])
    wide.columns = [f"{v}_{s}" for v, s in wide.columns]
    out = tests.merge(wide.reset_index(), on="contrast", how="left")
    both = (out.padj_all_up < alpha) & (out.padj_all_down < alpha)
    # fgsea gives no p-value when a set's statistics are too one-sided to permute.
    missing = out.padj_all_up.isna() | out.padj_all_down.isna()
    out["outcome"] = np.select(
        [missing, both & (out.NES_up > 0) & (out.NES_down < 0), both & (out.NES_up < 0) & (out.NES_down > 0)],
        ["not estimable", "replicates", "reverses"], "neither")
    return out


def gene_level_concordance(sig: pd.DataFrame, discovery: pd.DataFrame, target: pd.DataFrame, alpha: float) -> dict:
    """How the signature genes behave in a target contrast, gene by gene (added after the
    enrichment test, as a description of effect size): the share with the expected sign, the
    numbers significant with the expected and with the opposite sign, and the Spearman
    correlation of Wald statistics with the discovery contrast over all shared genes."""
    from scipy.stats import spearmanr
    both = discovery[["stat"]].join(target[["stat"]], lsuffix="_d", rsuffix="_t", how="inner").dropna()
    t = target.reindex(sig.gene_id.values)
    ok = t.stat.notna().to_numpy()
    want = np.where(sig.set.to_numpy() == "up", 1, -1)
    same = (np.sign(t.stat.to_numpy()) == want) & ok
    significant = (t.padj.to_numpy() < alpha) & ok
    return {"rho_wald_all_genes": float(spearmanr(both.stat_d, both.stat_t).statistic),
            "signature_genes_tested": int(ok.sum()), "share_expected_sign": float(same.sum() / max(ok.sum(), 1)),
            "significant_expected_sign": int((significant & same).sum()),
            "significant_opposite_sign": int((significant & ~same).sum()),
            "degs_in_contrast": int((target.padj < alpha).sum())}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--config", type=Path, default=Path("config/lesion_signature.yaml"))
    ap.add_argument("--de-root", type=Path, default=Path("results/de"))
    ap.add_argument("--sheet-dir", type=Path, default=Path("data/curated/sample_sheets"))
    ap.add_argument("--tx2gene", type=Path, required=True)
    ap.add_argument("--rscript", default="Rscript")
    ap.add_argument("--out-dir", type=Path, default=Path("results/lesion_signature"))
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    cfg = yaml.safe_load(open(args.config))
    args.out_dir.mkdir(parents=True, exist_ok=True)
    s = cfg["signature"]
    sig = signature(read_de(args.de_root, f"{s['dataset']}:{s['contrast']}"), s["padj"],
                    s["min_abs_log2fc_apeglm"], s["max_genes_per_set"])
    products = pd.read_csv(args.tx2gene, sep="\t").groupby("gene_id")["product"].first()
    sig["product"] = sig.gene_id.map(products)
    sig.to_csv(args.out_dir / "signature.tsv", sep="\t", index=False)
    tests = pd.DataFrame(cfg["tests"])
    tests.to_csv(args.out_dir / "tests.tsv", sep="\t", index=False)
    subprocess.run([args.rscript, "workflow/scripts/fgsea_signature.R", "--signature",
                    str(args.out_dir / "signature.tsv"), "--contrasts", str(args.out_dir / "tests.tsv"),
                    "--de-root", str(args.de_root), "--out", str(args.out_dir / "fgsea.tsv")], check=True)
    (args.out_dir / "tests.tsv").unlink()
    res = verdicts(pd.read_csv(args.out_dir / "fgsea.tsv", sep="\t"), tests, cfg["alpha"])
    discovery = read_de(args.de_root, f"{s['dataset']}:{s['contrast']}")
    extra = pd.DataFrame([gene_level_concordance(sig, discovery, read_de(args.de_root, c), cfg["alpha"])
                          for c in res.contrast])
    res = pd.concat([res, extra], axis=1)
    res.to_csv(args.out_dir / "replication.tsv", sep="\t", index=False)

    # module score against severity
    sev = cfg["severity"]
    counts = pd.read_csv(args.de_root / sev["dataset"] / "gene_counts.tsv.gz", sep="\t", index_col=0)
    expr = log_cpm(counts)
    up, down = sig.gene_id[sig.set == "up"].tolist(), sig.gene_id[sig.set == "down"].tolist()
    score = module_score(expr, [g for g in up if g in expr.index], [g for g in down if g in expr.index])
    sheet = pd.read_csv(args.sheet_dir / f"{sev['dataset']}.tsv", sep="\t").set_index("sample_id")
    per_fish = sheet.join(score.rename("module_score"))
    per_fish.reset_index()[["sample_id", "condition", "mean_gill_score", "amoebic_load_ct", "weight_g",
                            "module_score"]].to_csv(args.out_dir / "module_score_by_fish.tsv", sep="\t", index=False)
    rows = []
    for column, positive in ((sev["expect_positive"], True), (sev["expect_negative"], False), ("weight_g", None)):
        if positive is None:      # not a test: the known confounder, reported two-sided
            from scipy.stats import spearmanr
            r = spearmanr(per_fish.module_score, per_fish[column])
            rows.append({"variable": column, "expected": "none (confounder)", "rho": r.statistic,
                         "p": r.pvalue, "test": "two-sided"})
        else:
            rho, p = spearman_one_sided(per_fish.module_score.to_numpy(), per_fish[column].to_numpy(), positive)
            rows.append({"variable": column, "expected": "positive" if positive else "negative",
                         "rho": rho, "p": p, "test": "one-sided"})
    sev_table = pd.DataFrame(rows)
    sev_table.insert(0, "fish", len(per_fish))
    sev_table.to_csv(args.out_dir / "severity.tsv", sep="\t", index=False)

    # replicated core
    core = sig.copy()
    for key in cfg["core_contrasts"]:
        de = read_de(args.de_root, key)
        same = np.sign(de.log2FC_mle.reindex(core.gene_id).values) == np.where(core.set == "up", 1, -1)
        core[f"replicated_in_{key}"] = (de.padj.reindex(core.gene_id).values < cfg["alpha"]) & same
        core[f"log2FC_{key}"] = de.log2FC_apeglm.reindex(core.gene_id).values
    flags = [c for c in core.columns if c.startswith("replicated_in_")]
    core = core[core[flags].any(axis=1)].sort_values("stat", key=np.abs, ascending=False)
    core.to_csv(args.out_dir / "replicated_core.tsv", sep="\t", index=False)
    summary = {"signature_up": int((sig.set == "up").sum()), "signature_down": int((sig.set == "down").sum()),
               "outcomes": res.groupby("prediction").outcome.value_counts().unstack(fill_value=0).to_dict("index"),
               "core_genes": int(len(core)), "core_up": int((core.set == "up").sum()),
               "core_down": int((core.set == "down").sum())}
    (args.out_dir / "summary.json").write_text(json.dumps(summary, indent=1))
    log.info("lesion signature: %s", summary)
    return 0


if __name__ == "__main__":
    sys.exit(main())
