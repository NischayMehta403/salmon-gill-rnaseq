"""One-row-per-dataset summary of the reprocessed datasets: design, library, QC and DE.

Built only from committed tables: the analysis specs, sample sheets, QC summaries,
tissue-identity tables, the library-profile check and the DE summaries.

Usage: python -m sgr.dataset_summary [--results results] [--analyses config/analyses]
         [--curation config/dataset_curation.yaml] [--out results/tables/dataset_summary.tsv]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd
import yaml


def summarise(spec: dict, curation: dict, results: Path, profiles: pd.DataFrame) -> dict:
    aid = spec["id"]
    sheet = pd.read_csv(spec["sample_sheet"], sep="\t", dtype=str)
    excluded = spec.get("exclude_samples") or []
    cur = curation.get(spec["bioproject"], {})
    row = {"dataset": aid, "region": cur.get("region"), "geo_evidence_C02": (cur.get("scores") or {}).get("C02"),
           "runs": len(sheet), "analysed": len(sheet) - len(excluded), "excluded": ";".join(excluded),
           "layout": ";".join(sorted(set(sheet.layout))), "design": spec["design"],
           "length_offset": spec.get("length_offset", True)}
    q = results / "qc" / aid / "qc_summary.tsv"
    if q.exists():
        q = pd.read_csv(q, sep="\t")
        row.update({"salmon_library_type": ";".join(sorted(set(q.salmon_library_type))),
                    "median_reads_after_fastp_M": round(q.reads_after_filter.median() / 1e6, 2),
                    "median_percent_mapped": round(q.salmon_percent_mapped.median(), 1),
                    "runs_flagged_read_qc": int(q.filter(like="flag_").any(axis=1).sum())})
    t = results / "qc" / aid / "tissue_identity.tsv"
    if t.exists():
        t = pd.read_csv(t, sep="\t")
        row.update({"runs_flagged_tissue": int(t.flag_tissue_identity.sum()),
                    "median_rrna_read_share": round(t.rrna_read_share.median(), 3),
                    "median_gill_panel_tpm": round(t.gill_panel_tpm.median())})
    p = profiles[profiles.dataset == aid]
    if len(p):
        row.update({"library_profile": p.profile.iloc[0], "reverse_strand_share": p.reverse_strand_share.iloc[0]})
    d = results / "de" / aid / "de_summary.tsv"
    if d.exists():
        d = pd.read_csv(d, sep="\t")
        row.update({"contrasts": len(d), "genes_tested_max": int(d.genes_tested.max()),
                    "degs_padj05_range": f"{d['padj_lt_0.05'].min()}-{d['padj_lt_0.05'].max()}"})
    return row


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--results", type=Path, default=Path("results"))
    ap.add_argument("--analyses", type=Path, default=Path("config/analyses"))
    ap.add_argument("--curation", type=Path, default=Path("config/dataset_curation.yaml"))
    ap.add_argument("--out", type=Path, default=Path("results/tables/dataset_summary.tsv"))
    args = ap.parse_args(argv)
    curation = yaml.safe_load(open(args.curation))
    pf = args.results / "qc" / "position_bias.tsv"
    profiles = pd.read_csv(pf, sep="\t") if pf.exists() else pd.DataFrame(columns=["dataset"])
    rows = [summarise(yaml.safe_load(open(p)), curation, args.results, profiles)
            for p in sorted(args.analyses.glob("*.yaml"))]
    out = pd.DataFrame(rows)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, sep="\t", index=False)
    print(out.to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
