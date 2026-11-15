"""The rearing contrast of PRJNA852873 with tanks as the unit of replication
(DECISIONS.md D-025, deviations; added after phase 1 as an illustration).

Lorgen-Ritchie et al. 2024 held RAS-reared and loch-reared fish in three tanks per origin.
A test of rearing origin that treats the fish as independent ignores that fish of one tank
share an environment. Here the counts of the two fish of each tank and stimulation group
are summed, and the three tanks of each origin are compared. For a like-for-like reference,
the same fish are also analysed one by one, without the other stimulation group.
"""
from __future__ import annotations

import argparse
import logging
import subprocess
import sys
from pathlib import Path

import pandas as pd

log = logging.getLogger(__name__)


def tank_counts(counts: pd.DataFrame, sheet: pd.DataFrame, stim: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Counts summed over the fish of each tank of each rearing origin, for one stimulation
    group, with the matching sample table."""
    s = sheet[sheet.stim == stim]
    unit = s.rearing + "_" + s.tank
    summed = counts[s.sample_id].T.groupby(unit.values).sum().T
    col = pd.DataFrame({"sample": summed.columns, "rearing": [u.split("_")[0] for u in summed.columns]})
    return summed, col


def degs(table: Path, alpha: float = 0.05) -> dict:
    d = pd.read_csv(table, sep="\t")
    sig = d[d.padj < alpha]
    return {"genes_tested": int(d.padj.notna().sum()), "degs": int(len(sig)),
            "up": int((sig.log2FC_mle > 0).sum()), "down": int((sig.log2FC_mle < 0).sum())}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--counts", type=Path, default=Path("results/de/PRJNA852873/gene_counts.tsv.gz"))
    ap.add_argument("--sheet", type=Path, default=Path("data/curated/sample_sheets/PRJNA852873.tsv"))
    ap.add_argument("--phase1-dir", type=Path, default=Path("results/de/PRJNA852873"))
    ap.add_argument("--rscript", default="Rscript")
    ap.add_argument("--work-dir", type=Path, default=Path("work/tank_unit"))
    ap.add_argument("--out-dir", type=Path, default=Path("results/variance"))
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    args.work_dir.mkdir(parents=True, exist_ok=True)
    counts = pd.read_csv(args.counts, sep="\t", index_col=0)
    sheet = pd.read_csv(args.sheet, sep="\t")
    rows = []
    for stim, phase1 in (("control", "LOCH_control_vs_RAS_control"), ("polyIC", "LOCH_polyIC_vs_RAS_polyIC")):
        rows.append({"stimulation": stim, "unit": "fish, phase-1 model (24 fish, ~ tank + group)",
                     "units_per_origin": 6, **degs(args.phase1_dir / f"de_{phase1}.tsv.gz")})
        fish = sheet[sheet.stim == stim]
        tables = {"fish, this group only (~ rearing)": (counts[fish.sample_id],
                                                        pd.DataFrame({"sample": fish.sample_id, "rearing": fish.rearing}), 6),
                  "tank (counts summed over two fish)": (*tank_counts(counts, sheet, stim), 3)}
        for label, (m, col, n) in tables.items():
            tag = f"{stim}_{'tank' if label.startswith('tank') else 'fish'}"
            m.rename_axis("gene_id").to_csv(args.work_dir / f"{tag}.counts.tsv", sep="\t")
            col.to_csv(args.work_dir / f"{tag}.coldata.tsv", sep="\t", index=False)
            out = args.out_dir / f"tank_unit_{tag}.tsv.gz"
            subprocess.run([args.rscript, "workflow/scripts/deseq2_counts.R", "--counts",
                            str(args.work_dir / f"{tag}.counts.tsv"), "--coldata",
                            str(args.work_dir / f"{tag}.coldata.tsv"), "--factor", "rearing",
                            "--numerator", "LOCH", "--denominator", "RAS", "--min-samples", str(n),
                            "--out", str(out)], check=True)
            rows.append({"stimulation": stim, "unit": label, "units_per_origin": n, **degs(out)})
    res = pd.DataFrame(rows)
    res.to_csv(args.out_dir / "tank_unit_summary.tsv", sep="\t", index=False)
    log.info("\n%s", res.to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
