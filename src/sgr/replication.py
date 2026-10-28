"""Compare this project's within-study DE results with the counts published by the authors.

For every target in config/published_results.yaml, our DE table for the matching contrast
is re-thresholded at the authors' own cut-offs (adjusted p-value and |log2FC| on the MLE
scale). The DEG count, direction split and share of up-regulated genes are reported next
to the published values. This is a consistency check, not a test: reference, depth,
quantifier and model all differ (see the YAML header).

Usage: python -m sgr.replication --published config/published_results.yaml
         --de-root results/de --out results/tables/replication_checks.tsv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd
import yaml


def count_degs(de: pd.DataFrame, padj: float, abs_log2fc: float) -> dict:
    sig = de[de.padj.notna() & (de.padj < padj) & (de.log2FC_mle.abs() > abs_log2fc)]
    up, down = int((sig.log2FC_mle > 0).sum()), int((sig.log2FC_mle < 0).sum())
    return {"ours_degs": up + down, "ours_up": up, "ours_down": down,
            "ours_share_up": round(up / (up + down), 3) if up + down else None,
            "ours_genes_tested": int(de.padj.notna().sum())}


def compare(published: dict, de_root: Path) -> pd.DataFrame:
    rows = []
    for dataset, spec in published.items():
        thr = spec["threshold"]
        for t in spec["targets"]:
            f = de_root / dataset / f"de_{t['contrast']}.tsv.gz"
            row = {"dataset": dataset, "contrast": t["contrast"], "published_contrast": t["published_contrast"],
                   "threshold": f"padj < {thr['padj']}, |log2FC| > {thr['abs_log2fc']}",
                   "published_degs": t.get("degs"), "published_up": t.get("up"), "published_down": t.get("down"),
                   "published_share_up": t.get("share_up")}
            if row["published_share_up"] is None and t.get("up") is not None and t.get("degs"):
                row["published_share_up"] = round(t["up"] / t["degs"], 3)
            if f.exists():
                row.update(count_degs(pd.read_csv(f, sep="\t"), thr["padj"], thr["abs_log2fc"]))
                if row.get("published_degs"):
                    row["ratio_ours_to_published"] = round(row["ours_degs"] / row["published_degs"], 2)
            else:
                row["ours_degs"] = None
            row.update({"source": spec["source"], "published_method": spec["method"], "quote": t["quote"]})
            rows.append(row)
    return pd.DataFrame(rows)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--published", type=Path, default=Path("config/published_results.yaml"))
    ap.add_argument("--de-root", type=Path, default=Path("results/de"))
    ap.add_argument("--out", type=Path, default=Path("results/tables/replication_checks.tsv"))
    args = ap.parse_args(argv)
    d = compare(yaml.safe_load(open(args.published)), args.de_root)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    d.to_csv(args.out, sep="\t", index=False)
    cols = ["dataset", "contrast", "published_degs", "ours_degs", "published_share_up", "ours_share_up"]
    print(d[[c for c in cols if c in d]].to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
