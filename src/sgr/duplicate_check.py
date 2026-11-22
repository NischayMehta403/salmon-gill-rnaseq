"""Effect on differential expression of runs that the genotypes show to be one fish
(DECISIONS.md D-023, H-G3: "its effect on the differential expression is checked").

Leaving out one run of a duplicated pair always lowers the sample size, and with it the
number of significant genes. The fair comparison is therefore with leaving out any other
fish of the same group. For one group of one analysis, this module runs the dataset's own
DESeq2 script once per fish of the group, each time with that fish left out
(work/duplicate_check/), and compares every variant with the primary analysis: genes
significant, overlap with the primary set, and agreement of the shrunken fold changes.
If the duplicate made the group look more uniform than it is, the variants that leave out
one of its runs lose more genes than the others.

Usage:
  python -m sgr.duplicate_check run --spec config/analyses/GSE179972.yaml --group dpi=d00 \
      --flagged d00_F4 d00_F5 --rscript <dir>/Rscript [--jobs 4]
  python -m sgr.duplicate_check compare --spec ... --group ... --flagged ... --out TABLE
"""
from __future__ import annotations

import argparse
import logging
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

log = logging.getLogger(__name__)
WORK = Path("work/duplicate_check")


def variants(spec: dict, factor: str, level: str) -> list[str]:
    """Samples of one group that the primary analysis keeps, in sample-sheet order."""
    sheet = pd.read_csv(spec["sample_sheet"], sep="\t", dtype=str)
    keep = ~sheet.sample_id.isin(spec.get("exclude_samples") or [])
    return sheet.sample_id[keep & (sheet[factor] == level)].tolist()


def variant_spec(spec: dict, sample: str) -> dict:
    """The primary specification with one more sample left out."""
    out = dict(spec)
    out["id"] = f"{spec['id']}_drop_{sample}"
    out["exclude_samples"] = list(spec.get("exclude_samples") or []) + [sample]
    return out


def run(spec_path: Path, factor: str, level: str, rscript: str, jobs: int = 4) -> list[Path]:
    spec = yaml.safe_load(spec_path.read_text())
    (WORK / "specs").mkdir(parents=True, exist_ok=True)
    tasks = []
    for sample in variants(spec, factor, level):
        v = variant_spec(spec, sample)
        path = WORK / "specs" / f"{v['id']}.yaml"
        path.write_text(yaml.safe_dump(v, sort_keys=False))
        outdir = WORK / v["id"]
        if (outdir / "de_summary.tsv").exists():
            continue
        cmd = [rscript, "workflow/scripts/deseq2_within_study.R", "--spec", str(path),
               "--quant-dir", "work/salmon", "--tx2gene", "work/reference/Salmo_salar_refseq_rna.tx2gene.tsv",
               "--outdir", str(outdir)]
        tasks.append((v["id"], cmd))

    def go(task):
        name, cmd = task
        with open(WORK / f"{name}.log", "w") as fh:
            subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, check=True)
        return name

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for name in pool.map(go, tasks):
            log.info("finished %s", name)
    return [WORK / variant_spec(spec, s)["id"] for s in variants(spec, factor, level)]


def compare_tables(primary: pd.DataFrame, variant: pd.DataFrame, alpha: float = 0.05) -> dict:
    """Genes significant in each table, their overlap, and the Spearman correlation of the
    shrunken log2 fold changes over genes tested in both."""
    p = primary.set_index("gene_id")
    v = variant.set_index("gene_id")
    sig_p = set(p.index[p.padj < alpha])
    sig_v = set(v.index[v.padj < alpha])
    common = p.index.intersection(v.index)
    rho = pd.Series(p.loc[common, "log2FC_apeglm"]).corr(pd.Series(v.loc[common, "log2FC_apeglm"]),
                                                          method="spearman")
    return {"degs": len(sig_v), "degs_primary": len(sig_p), "shared_degs": len(sig_p & sig_v),
            "share_primary_retained": len(sig_p & sig_v) / len(sig_p) if sig_p else np.nan,
            "spearman_lfc": float(rho)}


def compare(spec_path: Path, factor: str, level: str, flagged: list[str]) -> pd.DataFrame:
    spec = yaml.safe_load(spec_path.read_text())
    rows = []
    for c in spec["contrasts"]:
        if level not in (c["numerator"], c["denominator"]) or c["factor"] != factor:
            continue
        primary = pd.read_csv(Path("results/de", spec["id"], f"de_{c['name']}.tsv.gz"), sep="\t")
        for sample in variants(spec, factor, level):
            vdir = WORK / variant_spec(spec, sample)["id"]
            table = vdir / f"de_{c['name']}.tsv.gz"
            if not (vdir / "de_summary.tsv").exists():      # written last: the variant is finished
                continue
            summ = pd.read_csv(vdir / "de_summary.tsv", sep="\t").set_index("contrast").loc[c["name"]]
            rows.append({"analysis": spec["id"], "contrast": c["name"], "left_out": sample,
                         "left_out_is_flagged": sample in flagged,
                         "n_numerator": int(summ.n_numerator), "n_denominator": int(summ.n_denominator),
                         **compare_tables(primary, pd.read_csv(table, sep="\t"))})
    out = pd.DataFrame(rows)
    if len(out):
        out["degs_rank"] = out.groupby("contrast").degs.rank(ascending=False, method="min").astype(int)
    return out


def summarise(t: pd.DataFrame) -> pd.DataFrame:
    """Per contrast: change in the number of significant genes, relative to the primary
    analysis, when a run of the duplicated pair is left out and when another fish is."""
    rows = []
    for (analysis, contrast), grp in t.groupby(["analysis", "contrast"], sort=False):
        change = 100 * (grp.degs / grp.degs_primary - 1)
        f, o = change[grp.left_out_is_flagged], change[~grp.left_out_is_flagged]
        rows.append({"analysis": analysis, "contrast": contrast, "degs_primary": int(grp.degs_primary.iloc[0]),
                     "fish_in_group": len(grp),
                     "change_pct_flagged": ";".join(f"{v:+.1f}" for v in f),
                     "change_pct_others_median": o.median(), "change_pct_others_min": o.min(),
                     "change_pct_others_max": o.max(),
                     "ranks_flagged": ";".join(str(int(r)) for r in grp.degs_rank[grp.left_out_is_flagged]),
                     "spearman_lfc_flagged_min": grp.spearman_lfc[grp.left_out_is_flagged].min(),
                     "spearman_lfc_others_min": grp.spearman_lfc[~grp.left_out_is_flagged].min()})
    return pd.DataFrame(rows)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("command", choices=["run", "compare"])
    ap.add_argument("--spec", type=Path, required=True)
    ap.add_argument("--group", required=True, help="FACTOR=LEVEL: the group holding the flagged runs")
    ap.add_argument("--flagged", nargs="+", required=True, help="sample IDs of the duplicated runs")
    ap.add_argument("--rscript", default="Rscript")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--out", type=Path)
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    factor, level = args.group.split("=", 1)
    if args.command == "run":
        run(args.spec, factor, level, args.rscript, args.jobs)
    else:
        t = compare(args.spec, factor, level, args.flagged)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        if args.out.exists():
            old = pd.read_csv(args.out, sep="\t")
            t = pd.concat([old[old.analysis != yaml.safe_load(args.spec.read_text())["id"]], t])
        t.to_csv(args.out, sep="\t", index=False)
        summarise(t).to_csv(args.out.with_name(args.out.stem + "_summary.tsv"), sep="\t", index=False)
        log.info("%d rows written to %s", len(t), args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
