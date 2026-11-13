"""Apply the screening rubric (config/screening_rubric.yaml) to the curated datasets.

Inputs: the inventory (one row per BioProject), the curation file (one record per
BioProject) and the rubric. Gates G1-G6 and criteria C05/C07 are computed from repository
metadata. The judgement criteria come from the curation file and are checked against the
rubric's allowed levels. The comparability class follows the rubric's ordered rules.

Outputs: dataset catalogue, screening scores, inclusion/exclusion log and shortlist.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import sys
from pathlib import Path

import pandas as pd
import yaml

LONG_READ = ("PacBio", "Sequel", "PromethION", "MinION", "GridION")
JUDGED = ["C01", "C02", "C03", "C04", "C06", "C08", "C09", "C10", "C11"]
ALL_CRITERIA = ["C01", "C02", "C03", "C04", "C05", "C06", "C07", "C08", "C09", "C10", "C11"]


def criterion_levels(rubric: dict) -> dict[str, set[int]]:
    out = {}
    for name, spec in rubric["criteria"].items():
        out[name.split("_")[0]] = {int(k) for k in spec["levels"]}
    return out


def sample_size_score(n: int) -> int:
    return 0 if n < 6 else 1 if n < 12 else 2 if n < 24 else 3


def sequencing_clarity(row: pd.Series) -> int:
    known = [row.layout in ("PAIRED", "SINGLE", "PAIRED; SINGLE"),
             bool(str(row.avgspotlen_gill).strip()),
             not set(str(row.library_selection).split("; ")) <= {"unspecified", "other", "nan"}]
    return 2 if all(known) else (1 if any(known) else 0)


def gates(row: pd.Series, cur: dict, min_samples: int) -> dict[str, bool]:
    overrides = cur.get("gate_overrides", {}) or {}
    long_read_only = all(any(lr in ins for lr in LONG_READ) for ins in str(row.instruments).split("; "))
    g = {
        "G1_species": True,  # the extract is filtered on organism == "Salmo salar"
        "G2_gill": row.n_runs_gill > 0,
        "G3_bulk_short_read": ("SINGLE CELL" not in str(row.library_source)) and not long_read_only,
        "G4_min_gill_samples": row.n_biosamples_gill >= min_samples,
        "G5_raw_reads_public": bool(row.all_gill_runs_on_s3),
        "G6_sample_resolution": row.n_biosamples_gill >= 2,
    }
    for k, v in overrides.items():
        if k in g:
            g[k] = not str(v).lower().startswith("fail")
    return g


def assign_class(g: dict[str, bool], s: dict[str, int]) -> str:
    if not (g["G1_species"] and g["G2_gill"] and g["G5_raw_reads_public"]):
        return "X_excluded"
    if not (g["G3_bulk_short_read"] and g["G4_min_gill_samples"] and g["G6_sample_resolution"]) or s["C03"] == 0:
        return "C3_qualitative"
    if s["C11"] >= 1:
        return "C1_within_study_location"
    return "C2_within_study_de"


def _pubs(cur: dict) -> tuple[str, str, str]:
    pubs = cur.get("publication") or []
    cites = "; ".join(p.get("citation", "") for p in pubs)
    dois = "; ".join(str(p["doi"]) for p in pubs if p.get("doi"))
    pmcids = "; ".join(p["pmcid"] for p in pubs if p.get("pmcid"))
    return cites, dois, pmcids


def screen(projects: pd.DataFrame, curation: dict, rubric: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    levels = criterion_levels(rubric)
    min_samples = int(rubric["gates"]["G4_min_gill_samples"]["threshold"])
    missing = set(projects.bioproject) - set(curation)
    extra = set(curation) - set(projects.bioproject)
    if missing or extra:
        raise ValueError(f"curation/inventory mismatch: missing {sorted(missing)}, extra {sorted(extra)}")
    # The date the records were checked, not the date this table is rebuilt.
    today = str(rubric.get("verification_date") or dt.date.today().isoformat())
    score_rows, cat_rows = [], []
    for _, row in projects.iterrows():
        cur = curation[row.bioproject]
        s = {k: int(v) for k, v in (cur.get("scores") or {}).items()}
        for k in JUDGED:
            if k not in s:
                raise ValueError(f"{row.bioproject}: criterion {k} not curated")
            if s[k] not in levels[k]:
                raise ValueError(f"{row.bioproject}: {k}={s[k]} not an allowed level {sorted(levels[k])}")
        s["C05"] = sample_size_score(int(row.n_biosamples_gill))
        s["C07"] = sequencing_clarity(row)
        g = gates(row, cur, min_samples)
        cls = assign_class(g, s)
        failed = [k for k, v in g.items() if not v]
        score_rows.append({"bioproject": row.bioproject, "label": cur.get("label", row.bioproject),
                           **{k: g[k] for k in g}, **{k: s[k] for k in ALL_CRITERIA},
                           "total_score": sum(s[k] for k in ALL_CRITERIA),
                           "max_score": 24, "class": cls, "failed_gates": "; ".join(failed),
                           "analysed": bool(cur.get("analysed", False)),
                           "analysis_note": cur.get("analysis_note", "")})
        cites, dois, pmcids = _pubs(cur)
        geo = cur.get("geography") or {}
        seq_type = ("single-nucleus RNA-seq" if not g["G3_bulk_short_read"] and "single-nucleus" in str(cur.get("context"))
                    else "long-read/mixed" if not g["G3_bulk_short_read"] else "bulk RNA-seq")
        cat_rows.append({
            "dataset_label": cur.get("label", row.bioproject), "bioproject": row.bioproject,
            "sra_study": row.sra_study, "linked_accessions": json.dumps(cur.get("linked", {}), ensure_ascii=False),
            "species": "Salmo salar", "gill_sample_types": row.tissues_all,
            "sequencing_type": seq_type, "library_layout": row.layout, "read_length_total_bp": row.avgspotlen_gill,
            "library_selection": row.library_selection, "instruments": row.instruments,
            "n_gill_runs": row.n_runs_gill, "n_gill_biosamples": row.n_biosamples_gill,
            "biological_context": cur.get("context"), "theme": cur.get("theme"), "design": cur.get("design"),
            "developmental_stage": cur.get("stage"), "region": cur.get("region", "Unknown"),
            # Confidence follows criterion C02: 3 named site/stock, 2 country in primary text,
            # 1 repository geo field only, 0 no evidence (a region given with 0 is a lead only).
            "region_confidence": {3: "high", 2: "medium", 1: "low", 0: "none"}[s["C02"]],
            "country": geo.get("country"), "stock_origin": geo.get("stock"), "site": geo.get("site"),
            "geographic_evidence": geo.get("evidence"), "within_study_contrast": cur.get("contrast_type"),
            "raw_reads": "SRA public; AWS open-data mirror" if row.all_gill_runs_on_s3 else "incomplete",
            "gill_data_gb": row.total_gb_gill, "first_public": row.first_release,
            "author_reference": cur.get("author_reference"),
            "publication": cites, "doi": dois, "pmcid": pmcids,
            "verification_level": cur.get("verification"), "verification_date": today,
            "record_check": cur.get("record_check"),
            "confounders": "; ".join(cur.get("confounders", []) or []),
            "class": cls,
        })
    return pd.DataFrame(score_rows), pd.DataFrame(cat_rows)


def decision(r: pd.Series) -> tuple[str, str]:
    if r["class"] == "X_excluded":
        return "excluded", f"failed gates: {r.failed_gates}"
    if r["class"] == "C3_qualitative":
        why = r.failed_gates or "conditions not recoverable from records (C03 = 0)"
        return "qualitative use only", why
    if r.analysed:
        return "included - analysed", "eligible and selected for reprocessing" + (
            f"; {r.analysis_note}" if r.get("analysis_note") else "")
    return "eligible - not analysed", "eligible; not reprocessed within this session's compute budget"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--projects", required=True, type=Path)
    ap.add_argument("--curation", required=True, type=Path)
    ap.add_argument("--rubric", required=True, type=Path)
    ap.add_argument("--catalogue", required=True, type=Path)
    ap.add_argument("--scores", required=True, type=Path)
    ap.add_argument("--log", required=True, type=Path)
    ap.add_argument("--shortlist", required=True, type=Path)
    args = ap.parse_args(argv)
    projects = pd.read_csv(args.projects, sep="\t")
    curation = yaml.safe_load(open(args.curation))
    rubric = yaml.safe_load(open(args.rubric))
    scores, catalogue = screen(projects, curation, rubric)
    for p in (args.catalogue, args.scores, args.log, args.shortlist):
        p.parent.mkdir(parents=True, exist_ok=True)
    catalogue.to_csv(args.catalogue, sep="\t", index=False)
    scores.to_csv(args.scores, sep="\t", index=False)
    log = scores[["bioproject", "label", "class", "total_score", "failed_gates", "analysed"]].copy()
    log[["decision", "reason"]] = scores.apply(lambda r: pd.Series(decision(r)), axis=1)
    log.to_csv(args.log, sep="\t", index=False)
    order = {"C1_within_study_location": 0, "C2_within_study_de": 1}
    short = scores[scores["class"].isin(order)].assign(_o=lambda d: d["class"].map(order))
    short = short.sort_values(["_o", "total_score"], ascending=[True, False]).drop(columns="_o")
    short = short.merge(catalogue[["bioproject", "region", "biological_context", "n_gill_biosamples"]], on="bioproject")
    short[["bioproject", "label", "class", "total_score", "region", "n_gill_biosamples",
           "biological_context", "analysed"]].to_csv(args.shortlist, sep="\t", index=False)
    print(log["decision"].value_counts().to_string())
    print(scores["class"].value_counts().to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
