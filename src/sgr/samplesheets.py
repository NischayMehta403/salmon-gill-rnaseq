"""Curated sample sheets for the datasets analysed in this project.

Each builder turns the SRA snapshot records of one study into a sample sheet with one row
per biological sample (one run per sample). Every design label comes from a stated source:
the SRA/BioSample attribute named in the builder, or a published supplementary table
matched to SRA runs by exact read count. Builders refuse to guess. A run that cannot be
attributed is excluded and listed in the ``excluded`` table with its reason.

Columns: sample_id, run, biosample, layout, read_length, spots, <design factors>, label_source
"""
from __future__ import annotations

import argparse
import json
import logging
import re
import sys
from pathlib import Path

import pandas as pd

log = logging.getLogger(__name__)


def _runs(inventory: pd.DataFrame, bioproject: str) -> pd.DataFrame:
    d = inventory[inventory.bioproject == bioproject].copy()
    d["attr_dict"] = d["attributes_json"].map(json.loads)
    return d


def _a(attrs: dict, key: str):
    v = attrs.get(key)
    return v[0] if isinstance(v, list) and len(v) == 1 else v


def _base(d: pd.DataFrame) -> pd.DataFrame:
    return pd.DataFrame({
        "run": d["acc"].values, "biosample": d["biosample"].values,
        "layout": d["librarylayout"].values, "read_length": d["avgspotlen"].values,
        "spots": d["spots"].astype("Int64").values, "mbytes": d["mbytes"].values,
    })


def emtab8855(inv: pd.DataFrame, **_) -> tuple[pd.DataFrame, pd.DataFrame]:
    """E-MTAB-8855 / PRJEB37113 (Krol et al. 2020). Site and PGD score from ENA sample
    attributes ``site`` and ``pgd_score``; sample number from ``submitter_id``
    ('E-MTAB-8855:Sample N')."""
    d = _runs(inv, "PRJEB37113")
    s = _base(d)
    s["sample_id"] = ["S" + re.sub(r"\D", "", _a(a, "submitter_id_sam").split(":")[1])
                      for a in d["attr_dict"]]
    s["site"] = [_a(a, "site_sam") for a in d["attr_dict"]]
    s["pgd"] = ["PGD" + str(_a(a, "pgd_score_sam")) for a in d["attr_dict"]]
    s["fish_id"] = [str(_a(a, "fish_id_sam")) for a in d["attr_dict"]]
    s["label_source"] = "ENA sample attributes site, pgd_score (ArrayExpress submission)"
    return s, pd.DataFrame(columns=["run", "reason"])


def gse179972(inv: pd.DataFrame, tables_dir: Path, **_) -> tuple[pd.DataFrame, pd.DataFrame]:
    """GSE179972 / PRJNA745995 (Talbot et al. 2021). SRA records carry no time labels, so
    days post-inoculation come from Supplementary Table S1, matched to runs by exact raw
    read-pair count (30/30 unique matches; see data/curated/sample_maps/)."""
    d = _runs(inv, "PRJNA745995")
    s = _base(d)
    m = pd.read_csv(tables_dir / "PRJNA745995_talbot2021_tableS1_match.tsv", sep="\t")
    s = s.merge(m[["run", "paper_sample", "dpi", "fish"]], on="run", how="left", validate="1:1")
    bad = s[s.dpi.isna()]
    s = s.dropna(subset=["dpi"])
    s["dpi"] = s["dpi"].astype(int).map(lambda x: f"d{x:02d}")
    s["sample_id"] = s["dpi"] + "_F" + s["fish"].astype(int).astype(str)
    s["label_source"] = "Talbot et al. 2021 Supplementary Table S1, exact read-count match"
    return s, pd.DataFrame({"run": bad.run, "reason": "no Table S1 match"})


def gse166760(inv: pd.DataFrame, tables_dir: Path, **_) -> tuple[pd.DataFrame, pd.DataFrame]:
    """GSE166760 / PRJNA701915 (Botwright et al. 2021), gill biopsies only. Library identity
    comes from the paper's Supplementary Table 1, matched to runs by read-pair count to
    0.01 M. The three true lesion libraries are labelled 'gill' in GEO. The three runs
    labelled 'gill AGD lesion' are absent from the paper's library table and have shorter,
    variable reads, so they are excluded as non-independent/derived (pseudo-replication)."""
    d = _runs(inv, "PRJNA701915")
    s = _base(d)
    m = pd.read_csv(tables_dir / "PRJNA701915_botwright2021_table1_match.tsv", sep="\t")
    s = s.merge(m[["run", "paper_library", "group", "fish"]], on="run", how="left")
    bad = s[s.group.isna()]
    s = s.dropna(subset=["group"]).copy()
    s["sample_id"] = s["paper_library"]
    s["label_source"] = "Botwright et al. 2021 Supplementary Table 1, read-count match"
    return s, pd.DataFrame({"run": bad.run, "reason": "not in paper library table "
                            "('gill AGD lesion' runs with trimmed reads; likely derived data)"})


def prjna852873(inv: pd.DataFrame, **_) -> tuple[pd.DataFrame, pd.DataFrame]:
    """PRJNA852873 (Lorgen-Ritchie et al. 2024). Rearing system and stimulation from the
    BioSample attribute ``treatment`` ('RAS control', 'LOCH poly I:C', ...); tank and sex
    from ``tank`` and the SRA sex field."""
    d = _runs(inv, "PRJNA852873")
    s = _base(d)
    treat = [_a(a, "treatment_sam_ss_dpl55") for a in d["attr_dict"]]
    s["rearing"] = [t.split()[0] for t in treat]
    s["stim"] = ["polyIC" if "poly" in t else "control" for t in treat]
    s["group"] = s["rearing"] + "_" + s["stim"]
    s["tank"] = ["T" + str(_a(a, "tank_sam_s_dpl142")) for a in d["attr_dict"]]
    s["sex"] = [str(_a(a, "sex_calc")) for a in d["attr_dict"]]
    s["sample_id"] = d["sample_name"].values
    s["label_source"] = "BioSample attributes treatment, tank; SRA sex"
    return s, pd.DataFrame(columns=["run", "reason"])


def prjna816922(inv: pd.DataFrame, **_) -> tuple[pd.DataFrame, pd.DataFrame]:
    """PRJNA816922 (Monette & Velotta 2022; USDA NCWMAC stock). Salinity and stress from the
    BioSample attributes ``salinity`` and ``treatment``."""
    d = _runs(inv, "PRJNA816922")
    s = _base(d)
    s["salinity"] = [{"Freshwater": "FW", "Seawater": "SW"}[_a(a, "salinity_sam")] for a in d["attr_dict"]]
    s["stress"] = [_a(a, "treatment_sam_ss_dpl55").lower() for a in d["attr_dict"]]
    s["group"] = s["salinity"] + "_" + s["stress"]
    s["sample_id"] = d["sample_name"].values
    s["label_source"] = "BioSample attributes salinity, treatment"
    return s, pd.DataFrame(columns=["run", "reason"])


def prjna1244153(inv: pd.DataFrame, **_) -> tuple[pd.DataFrame, pd.DataFrame]:
    """PRJNA1244153 (GSE293344, Vidal et al. 2025; complex gill disease, sea-cage farm in the
    Aysen Region, Chile, per the GEO series record). Groups from the BioSample attribute ``treatment``: Control,
    CGDndt (non-damaged tissue) and CGDdt (damaged tissue)."""
    d = _runs(inv, "PRJNA1244153")
    s = _base(d)
    s["group"] = [_a(a, "treatment_sam_ss_dpl55") for a in d["attr_dict"]]
    s["sample_id"] = d["sample_name"].values
    s["label_source"] = "BioSample attribute treatment"
    return s, pd.DataFrame(columns=["run", "reason"])


def emtab8276(inv: pd.DataFrame, **_) -> tuple[pd.DataFrame, pd.DataFrame]:
    """E-MTAB-8276 / PRJEB34224 (Iversen et al. 2020, 2021), short-day-then-continuous-light
    (SP->LL) arm only (DECISIONS.md D-010). Photoperiod, salinity and day come from the ENA
    experimental-factor attributes. Each label is cross-checked against the submitter's
    library name (e.g. 'T4_SPLL_SW3_s'), and any disagreement raises."""
    d = _runs(inv, "PRJEB34224")
    s = _base(d)
    photo = {"continuous light regimen": "LL", "short day length regimen": "SP",
             "short day length regimen then continuous light regimen": "SPLL"}
    salt = {"fresh water": "FW", "salt water": "SW"}
    s["photoperiod"] = [photo[_a(a, "experimental_factor__growth_condition_exp")] for a in d["attr_dict"]]
    s["salinity"] = [salt[_a(a, "experimental_factor__environmental_stress_exp")] for a in d["attr_dict"]]
    days = [int(_a(a, "experimental_factor__time_exp")) for a in d["attr_dict"]]
    s["day"] = [f"d{x:03d}" for x in days]
    s["sample_id"] = d["library_name"].str.replace(r"_s$", "", regex=True).values
    parts = s.sample_id.str.extract(r"^(T\d)_([A-Z]+)_([A-Z]{2})\d+$")
    if parts.isna().any().any() or (parts[1] != s.photoperiod).any() or (parts[2] != s.salinity).any():
        raise ValueError("E-MTAB-8276: library names disagree with the experimental-factor attributes")
    if (pd.Series(days).groupby(parts[0].values).nunique() > 1).any():
        raise ValueError("E-MTAB-8276: a sampling point (T1-T6) maps to more than one day")
    s["group"] = s.salinity + "_" + s.day
    s["label_source"] = "ENA experimental-factor attributes growth_condition, environmental_stress, time"
    keep = (s.photoperiod == "SPLL").to_numpy()
    excluded = pd.DataFrame({"run": s.run[~keep],
                             "reason": "photoperiod arm " + s.photoperiod[~keep] + " outside the analysed SP->LL subset (D-010)"})
    return s[keep].reset_index(drop=True), excluded


def prjna1116796(inv: pd.DataFrame, **_) -> tuple[pd.DataFrame, pd.DataFrame]:
    """PRJNA1116796 (Culbert et al. 2025; University of Guelph; LaHave River stock). Eight
    freshwater-acclimated and eight seawater-acclimated juveniles; gill filaments of each
    fish were cultured for 24 h with vehicle, urocortin-3 or CRF-a. Salinity and
    treatment come from the BioSample attributes ``sample_type`` and ``treatment``. Each is
    cross-checked against the sample name ('freshwater_fish3_ucn3') and the library name
    ('fw.f3.ucn3'), and any disagreement raises. Collection dates run 2023-01-01 to 2023-01-08,
    one per fish number, and look like placeholders, so they are not used."""
    d = _runs(inv, "PRJNA1116796")
    s = _base(d)
    stype = [_a(a, "sample_type_sam_ss_dpl131") for a in d["attr_dict"]]
    treat = [_a(a, "treatment_sam_ss_dpl55") for a in d["attr_dict"]]
    s["salinity"] = [{"freshwater": "FW", "seawater": "SW"}[t] for t in stype]
    s["treatment"] = treat
    name = d["sample_name"].str.extract(r"^(freshwater|seawater)_fish(\d+)_(control|ucn3|crfa)$")
    lib = d["library_name"].str.extract(r"^(fw|sw)\.f(\d+)\.(veh|ucn3|crfa)$")
    if (name.isna().any().any() or lib.isna().any().any() or (name[0].values != stype).any()
            or (name[2].values != s.treatment.values).any() or (name[1].values != lib[1].values).any()
            or (lib[0].str.upper().values != s.salinity.values).any()
            or (lib[2].replace({"veh": "control"}).values != s.treatment.values).any()):
        raise ValueError("PRJNA1116796: sample or library names disagree with the BioSample attributes")
    s["fish"] = s.salinity + "_f" + name[1].values
    s["group"] = s.salinity + "_" + s.treatment
    s["sample_id"] = s.fish + "_" + s.treatment
    s["label_source"] = "BioSample attributes sample_type, treatment; cross-checked with sample and library names"
    return s, pd.DataFrame(columns=["run", "reason"])


def prjna552604(inv: pd.DataFrame, tables_dir: Path, **_) -> tuple[pd.DataFrame, pd.DataFrame]:
    """PRJNA552604 (Robledo et al. 2020; Landcatch stock, AGD challenge at Machrihanish,
    Scotland). All fish are infected. Resistance class, gill scores, amoebic load (qPCR Ct;
    a high Ct is a low load), weight and length come from the paper's Additional file 3,
    whose sample IDs equal the SRA sample names (DECISIONS.md D-022)."""
    d = _runs(inv, "PRJNA552604")
    s = _base(d)
    s["sample_name"] = d["sample_name"].values
    m = pd.read_csv(tables_dir / "PRJNA552604_robledo2020_file3_match.tsv", sep="\t")
    cols = ["run", "condition", "mean_gill_score", "amoebic_load_ct", "weight_g", "length_mm", "finclip"]
    s = s.merge(m[cols], on="run", how="left", validate="1:1")
    if s.condition.isna().any():
        raise ValueError("PRJNA552604: a run has no phenotype row")
    s["sample_id"] = "F" + s.pop("sample_name")
    s["label_source"] = "Robledo et al. 2020 Additional file 3, sample ID equals the SRA sample name"
    return s, pd.DataFrame(columns=["run", "reason"])


BUILDERS = {"E-MTAB-8855": emtab8855, "GSE179972": gse179972, "GSE166760": gse166760,
            "PRJNA852873": prjna852873, "PRJNA816922": prjna816922, "PRJNA1244153": prjna1244153,
            "E-MTAB-8276": emtab8276, "PRJNA1116796": prjna1116796, "PRJNA552604": prjna552604}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--inventory", required=True, type=Path, help="gill_candidate_runs.tsv.gz")
    ap.add_argument("--maps-dir", required=True, type=Path, help="data/curated/sample_maps")
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--only", nargs="*")
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    inv = pd.read_csv(args.inventory, sep="\t")
    args.out_dir.mkdir(parents=True, exist_ok=True)
    for name, fn in BUILDERS.items():
        if args.only and name not in args.only:
            continue
        sheet, excluded = fn(inv, tables_dir=args.maps_dir)
        if sheet.sample_id.duplicated().any() or sheet.run.duplicated().any():
            raise ValueError(f"{name}: duplicated sample_id or run")
        front = ["sample_id", "run", "biosample", "layout", "read_length", "spots", "mbytes"]
        sheet = sheet[front + [c for c in sheet.columns if c not in front]].sort_values("sample_id")
        sheet.to_csv(args.out_dir / f"{name}.tsv", sep="\t", index=False)
        excluded.to_csv(args.out_dir / f"{name}.excluded.tsv", sep="\t", index=False)
        log.info("%s: %d samples, %d excluded runs", name, len(sheet), len(excluded))
    return 0


if __name__ == "__main__":
    sys.exit(main())
