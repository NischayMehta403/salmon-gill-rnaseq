"""Collect per-run read-QC (fastp) and quantification (Salmon) metrics into one table.

Flags (see docs/methods_and_limitations.md): mapping rate < 50%, Q30 after filtering
< 80%, > 20% of reads removed by fastp, and inferred library type differing from the
dataset majority.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd


def run_metrics(salmon_dir: Path, fastp_json: Path) -> dict:
    f = json.loads(fastp_json.read_text())
    meta = json.loads((salmon_dir / "aux_info" / "meta_info.json").read_text())
    lib = json.loads((salmon_dir / "lib_format_counts.json").read_text())
    before, after = f["summary"]["before_filtering"], f["summary"]["after_filtering"]
    fr = f.get("filtering_result", {})
    return {
        "reads_in": before["total_reads"],
        "reads_after_filter": after["total_reads"],
        "fraction_removed": round(1 - after["total_reads"] / max(before["total_reads"], 1), 4),
        "q30_before": before["q30_rate"],
        "q30_after": after["q30_rate"],
        "gc_after": after["gc_content"],
        "mean_read_length_after": after.get("read1_mean_length"),
        "duplication_rate": f.get("duplication", {}).get("rate"),
        "adapter_trimmed_reads": f.get("adapter_cutting", {}).get("adapter_trimmed_reads"),
        "low_quality_reads": fr.get("low_quality_reads"),
        "salmon_fragments_processed": meta.get("num_processed"),
        "salmon_fragments_mapped": meta.get("num_mapped"),
        "salmon_percent_mapped": meta.get("percent_mapped"),
        "salmon_library_type": lib.get("expected_format"),
        "salmon_version": meta.get("salmon_version"),
    }


def summarise(sample_sheet: Path, salmon_root: Path, fastp_root: Path) -> pd.DataFrame:
    ss = pd.read_csv(sample_sheet, sep="\t", dtype=str)
    rows = []
    for _, r in ss.iterrows():
        m = run_metrics(salmon_root / r.run, fastp_root / f"{r.run}.fastp.json")
        rows.append({"sample_id": r.sample_id, "run": r.run, **m})
    d = pd.DataFrame(rows)
    majority = d.salmon_library_type.mode().iat[0]
    d["flag_low_mapping"] = d.salmon_percent_mapped < 50
    d["flag_low_q30"] = d.q30_after < 0.80
    d["flag_high_removal"] = d.fraction_removed > 0.20
    d["flag_libtype_mismatch"] = d.salmon_library_type != majority
    return d


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--sample-sheet", required=True, type=Path)
    ap.add_argument("--salmon-root", required=True, type=Path)
    ap.add_argument("--fastp-root", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args(argv)
    d = summarise(args.sample_sheet, args.salmon_root, args.fastp_root)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    d.to_csv(args.out, sep="\t", index=False)
    return 0


if __name__ == "__main__":
    sys.exit(main())
