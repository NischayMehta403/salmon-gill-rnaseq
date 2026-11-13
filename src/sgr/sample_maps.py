"""Recover sample labels that the SRA records lack, from published supplementary tables.

Both papers report per-library read counts, and SRA reports per-run spot counts, so runs
can be matched to libraries without guessing. A match must be unique and exact (to the
precision the paper prints); otherwise the builder fails.

* Talbot et al. 2021 (PMC8526816), Supplementary Table S1: raw read pairs per sample,
  given as exact integers -> PRJNA745995 (GSE179972).
* Botwright et al. 2021 (PMC8202022), Supplementary Table 1: paired-end reads (M), given
  to 0.01 M -> PRJNA701915 (GSE166760).
* Robledo et al. 2020 (PMC7106639), Additional file 3: phenotypes per sample. Its sample
  IDs equal the SRA sample names, so no read-count matching is needed -> PRJNA552604.
Supplementary files are read from the PMC open-access bucket (CC BY licences).
"""
from __future__ import annotations

import argparse
import io
import logging
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd

from . import httprange

log = logging.getLogger(__name__)
PMC = "https://pmc-oa-opendata.s3.amazonaws.com"


def talbot_table_s1() -> pd.DataFrame:
    with tempfile.TemporaryDirectory() as tmp:
        docx = Path(tmp, "s1.docx")
        docx.write_bytes(httprange.get(f"{PMC}/PMC8526816.1/41598_2021_99996_MOESM1_ESM.docx"))
        text = subprocess.run(["pandoc", "-t", "plain", "--columns=250", str(docx)],
                              check=True, capture_output=True, text=True).stdout
    rows = re.findall(r"^\s*(\d+)\s*dpi\s*_?F(\d)\s+([\d,]+)\s", text, re.M)
    t = pd.DataFrame(rows, columns=["dpi", "fish", "raw_read_pairs"])
    t["raw_read_pairs"] = t.raw_read_pairs.str.replace(",", "").astype(int)
    t["dpi"], t["fish"] = t.dpi.astype(int), t.fish.astype(int)
    t["paper_sample"] = t.dpi.astype(str) + "dpi_F" + t.fish.astype(str)
    if len(t) != 30:
        raise ValueError(f"expected 30 rows in Talbot Table S1, parsed {len(t)}")
    return t


def botwright_table1() -> pd.DataFrame:
    raw = pd.read_excel(io.BytesIO(httprange.get(f"{PMC}/PMC8202022.1/Table_1.xlsx")), header=None)
    t = raw.iloc[3:, [0, 5]].dropna(subset=[0])
    t.columns = ["paper_library", "paired_end_reads_M"]
    t = t[t.paper_library.str.contains("GILL|LES", regex=True)].copy()
    t["paper_library"] = t.paper_library.str.rstrip("*")
    t["group"] = t.paper_library.map(lambda x: "naive" if x.startswith("C_") else
                                     ("lesion" if "_LES_" in x else "distal"))
    t["fish"] = t.paper_library.str.extract(r"F(\d+)")[0].map(lambda x: f"F{x}")
    return t


def robledo_additional_file3() -> pd.DataFrame:
    raw = pd.read_excel(io.BytesIO(httprange.get(f"{PMC}/PMC7106639.1/12864_2020_6694_MOESM3_ESM.xlsx")))
    t = raw.rename(columns={"ID": "sample_name", "Tissue": "tissue", "Condition": "condition",
                            "First gill score": "gill_score_1", "Second gill score": "gill_score_2",
                            "mean gill score": "mean_gill_score", "Weight": "weight_g",
                            "Length": "length_mm", "Ct": "amoebic_load_ct"})
    t["condition"] = t.condition.str.lower()
    if not set(t.condition) <= {"resistant", "susceptible"}:
        raise ValueError("unexpected condition labels in Robledo Additional file 3")
    return t


def match_robledo(inv: pd.DataFrame) -> pd.DataFrame:
    s = inv[inv.bioproject == "PRJNA552604"][["acc", "sample_name"]].rename(columns={"acc": "run"})
    t = robledo_additional_file3()
    m = s.merge(t[t.tissue == "Gill"], on="sample_name", how="left", validate="1:1")
    if m.condition.isna().any():
        raise ValueError("a PRJNA552604 gill run has no row in Robledo Additional file 3")
    return m.drop(columns="tissue").assign(
        match_rule="SRA sample name equals the ID column", source="PMC7106639 Additional file 3")


def match_talbot(inv: pd.DataFrame) -> pd.DataFrame:
    s = inv[inv.bioproject == "PRJNA745995"][["acc", "spots"]].rename(columns={"acc": "run"})
    t = talbot_table_s1()
    m = t.merge(s.assign(raw_read_pairs=s.spots.round().astype(int)), on="raw_read_pairs", how="left")
    if m.run.isna().any() or m.run.duplicated().any() or len(m) != len(s):
        raise ValueError("Talbot Table S1 does not match SRA runs one-to-one")
    return m[["run", "paper_sample", "dpi", "fish", "raw_read_pairs"]].assign(
        match_rule="exact integer read-pair count", source="PMC8526816 Supplementary Table S1")


def match_botwright(inv: pd.DataFrame) -> pd.DataFrame:
    s = inv[inv.bioproject == "PRJNA701915"][["acc", "spots"]].rename(columns={"acc": "run"})
    s["spots_M"] = (s.spots / 1e6).round(2)
    t = botwright_table1()
    t = t[t.paired_end_reads_M.notna()].copy()  # INF_LES_F7 failed QC and was not sequenced
    t["spots_M"] = t.paired_end_reads_M.astype(float).round(2)
    m = t.merge(s, on="spots_M", how="left")
    if m.run.isna().any() or m.run.duplicated().any():
        raise ValueError("Botwright Table 1 does not match SRA runs one-to-one")
    return m[["run", "paper_library", "group", "fish", "paired_end_reads_M"]].assign(
        match_rule="read pairs equal at 0.01 M", source="PMC8202022 Supplementary Table 1")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--inventory", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    inv = pd.read_csv(args.inventory, sep="\t")
    args.out_dir.mkdir(parents=True, exist_ok=True)
    for name, fn in [("PRJNA745995_talbot2021_tableS1_match.tsv", match_talbot),
                     ("PRJNA701915_botwright2021_table1_match.tsv", match_botwright),
                     ("PRJNA552604_robledo2020_file3_match.tsv", match_robledo)]:
        m = fn(inv)
        m.to_csv(args.out_dir / name, sep="\t", index=False)
        log.info("%s: %d runs matched", name, len(m))
    return 0


if __name__ == "__main__":
    sys.exit(main())
