"""Build the gill RNA-seq candidate inventory from the SRA metadata snapshot extract.

Outputs
-------
runs table      every *S. salar* RNA-seq run whose metadata mention gill tissue, with core
                technical fields and the raw attribute JSON (for curation)
projects table  one row per BioProject: counts, tissues, platforms, read layout/length,
                geographic fields and the attributes that vary among its gill samples
funnel          counts at each discovery step (for the PRISMA-style flow figure)
"""
from __future__ import annotations

import argparse
import json
import logging
import re
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

log = logging.getLogger(__name__)
GILL_RE = re.compile(r"gill|branch", re.I)
TISSUE_KEYS = ("tissue_sam_ss_dpl145", "tissue_type_sam_s_dpl410", "organism_part_sam",
               "source_name_sam", "tissue_sam", "cell_type_sam")
# Attribute keys that describe bookkeeping rather than biology; ignored as design factors.
BOOKKEEPING = re.compile(
    r"^(bases|bytes|run_file_create_date|primary_search|ena_|insdc_|external_id|submitter_id|"
    r"broker_name|common_name|scientific_name|sample_name|geo_accession|filename|sample_id|"
    r"fish_?id|animal_id|individual|fishsampleid|replicate|isolate_sam|ena_status|"
    r"sex_calc)", re.I)


def _scalar(v):
    if isinstance(v, list):
        return v[0] if len(v) == 1 else "; ".join(map(str, v))
    return v


# Only tissue-describing fields decide whether a sample *is* gill; a disease name such as
# "amoebic gill disease" on a head-kidney sample must not count.
TISSUE_FIELD_RE = re.compile(r"tissue|organism_part|source_name|sample_type|cell_type|body_site|"
                             r"timepoint|material", re.I)


def gill_hits(attrs: dict) -> dict:
    return {k: _scalar(v) for k, v in attrs.items()
            if TISSUE_FIELD_RE.search(k) and GILL_RE.search(json.dumps(v))}


def gill_mentions_elsewhere(attrs: dict) -> dict:
    return {k: _scalar(v) for k, v in attrs.items()
            if not TISSUE_FIELD_RE.search(k) and GILL_RE.search(json.dumps(v))}


def tissue_value(attrs: dict) -> str | None:
    for k in TISSUE_KEYS:
        if k in attrs:
            return str(_scalar(attrs[k]))
    return None


def load_runs(parquet: Path) -> pd.DataFrame:
    df = pd.read_parquet(parquet)
    df["attrs"] = df["jattr"].map(lambda j: json.loads(j) if isinstance(j, str) else {})
    df["bases"] = df["attrs"].map(lambda a: a.get("bases"))
    df["spots"] = (df["bases"] / df["avgspotlen"]).round()
    df["on_s3"] = df["datastore_provider"].map(lambda v: v is not None and "s3" in list(v))
    return df


def build(parquet: Path):
    df = load_runs(parquet)
    funnel = [("S. salar runs in SRA snapshot", len(df), df.bioproject.nunique())]
    rna = df[df.assay_type.isin(["RNA-Seq", "ssRNA-seq"])].copy()
    funnel.append(("RNA-seq assay", len(rna), rna.bioproject.nunique()))
    rna["gill_fields"] = rna["attrs"].map(gill_hits)
    rna["tissue_raw"] = rna["attrs"].map(tissue_value)
    has_tissue_field = rna["attrs"].map(lambda a: any(TISSUE_FIELD_RE.search(k) for k in a))
    # Sample/library names are used only when no tissue-type field exists at all.
    text_hit = ~has_tissue_field & (rna.library_name.fillna("").str.contains(GILL_RE)
                                    | rna.sample_name.fillna("").str.contains(GILL_RE))
    rna["is_gill"] = rna.gill_fields.map(bool) | text_hit
    elsewhere = rna["attrs"].map(gill_mentions_elsewhere).map(bool)
    funnel.append(("RNA-seq runs with 'gill' only outside tissue fields (excluded)",
                   int((elsewhere & ~rna.is_gill).sum()),
                   rna[elsewhere & ~rna.is_gill].bioproject.nunique()))
    rna["tissue_raw"] = rna["attrs"].map(tissue_value)
    gill = rna[rna.is_gill].copy()
    funnel.append(("gill tissue in sample metadata", len(gill), gill.bioproject.nunique()))

    run_cols = ["acc", "bioproject", "sra_study", "experiment", "biosample", "sample_name",
                "library_name", "center_name", "releasedate", "instrument", "platform",
                "librarylayout", "librarysource", "libraryselection", "avgspotlen", "spots",
                "bases", "mbytes", "tissue_raw", "geo_loc_name_country_calc", "on_s3"]
    runs = gill[run_cols].copy()
    runs["geo_loc_name"] = gill["geo_loc_name_sam"].map(_scalar)
    runs["collection_date"] = gill["collection_date_sam"].map(_scalar)
    runs["gill_fields"] = gill["gill_fields"].map(json.dumps)
    runs["attributes_json"] = gill["jattr"]

    rows = []
    for proj, sub in rna[rna.bioproject.isin(gill.bioproject.unique())].groupby("bioproject"):
        g = sub[sub.is_gill]
        attr_vals: dict[str, set] = {}
        for a in g["attrs"]:
            for k, v in a.items():
                if not BOOKKEEPING.search(k):
                    attr_vals.setdefault(k, set()).add(json.dumps(_scalar(v)))
        varying = {k: len(v) for k, v in attr_vals.items() if len(v) > 1}
        tissues = Counter(str(t) for t in sub.tissue_raw)
        rows.append({
            "bioproject": proj,
            "sra_study": sub.sra_study.iloc[0],
            "center_name": sub.center_name.iloc[0],
            "first_release": str(sub.releasedate.min()),
            "n_runs_rnaseq": len(sub),
            "n_runs_gill": len(g),
            "n_biosamples_gill": g.biosample.nunique(),
            "runs_per_gill_biosample": round(len(g) / max(g.biosample.nunique(), 1), 2),
            "tissues_all": "; ".join(f"{t} ({n})" for t, n in tissues.most_common()),
            "library_source": "; ".join(sorted(set(sub.librarysource))),
            "library_selection": "; ".join(sorted(set(sub.libraryselection.astype(str)))),
            "layout": "; ".join(sorted(set(g.librarylayout))),
            "avgspotlen_gill": "; ".join(str(int(x)) for x in sorted(set(g.avgspotlen.dropna()))),
            "instruments": "; ".join(sorted(set(g.instrument))),
            "median_spots_gill_run": int(g.spots.median()) if g.spots.notna().any() else None,
            "total_gb_gill": round(g.mbytes.sum() / 1024, 1),
            "all_gill_runs_on_s3": bool(g.on_s3.all()),
            "country_calc": "; ".join(sorted(set(map(str, g.geo_loc_name_country_calc.dropna())))),
            "geo_loc_name": "; ".join(sorted(set(map(str, g.geo_loc_name_sam.map(_scalar).dropna())))),
            "varying_attributes_gill": json.dumps(varying, sort_keys=True),
        })
    projects = pd.DataFrame(rows).sort_values("first_release")
    return runs.sort_values(["bioproject", "acc"]), projects, pd.DataFrame(
        funnel, columns=["step", "runs", "bioprojects"])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--sra-parquet", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    runs, projects, funnel = build(args.sra_parquet)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    runs.to_csv(args.out_dir / "gill_candidate_runs.tsv.gz", sep="\t", index=False)
    projects.to_csv(args.out_dir / "gill_candidate_projects.tsv", sep="\t", index=False)
    funnel.to_csv(args.out_dir / "discovery_funnel.tsv", sep="\t", index=False)
    log.info("funnel:\n%s", funnel.to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
