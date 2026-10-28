import sys
from pathlib import Path

import pandas as pd
import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from sgr import screening  # noqa: E402

RUBRIC = yaml.safe_load(open(ROOT / "config/screening_rubric.yaml"))
GOOD = {"C01": 2, "C02": 3, "C03": 2, "C04": 1, "C06": 2, "C08": 2, "C09": 2, "C10": 2, "C11": 0}


def project(**kw):
    base = dict(bioproject="PRJTEST", sra_study="SRPTEST", n_runs_gill=12, n_biosamples_gill=12,
                library_source="TRANSCRIPTOMIC", instruments="Illumina NovaSeq 6000", layout="PAIRED",
                avgspotlen_gill="300", library_selection="PolyA", all_gill_runs_on_s3=True,
                tissues_all="gill (12)", total_gb_gill=10.0, first_release="2024-01-01")
    base.update(kw)
    return pd.DataFrame([base])


def run(proj, scores=None, **cur):
    curation = {"PRJTEST": {"scores": scores or dict(GOOD), **cur}}
    s, c = screening.screen(proj, curation, RUBRIC)
    return s.iloc[0]


def test_eligible_dataset_is_c2():
    assert run(project())["class"] == "C2_within_study_de"


def test_location_contrast_gives_c1():
    assert run(project(), scores=dict(GOOD, C11=2))["class"] == "C1_within_study_location"


def test_too_few_samples_is_qualitative():
    r = run(project(n_biosamples_gill=4, n_runs_gill=4))
    assert r["class"] == "C3_qualitative" and "G4_min_gill_samples" in r.failed_gates


def test_unrecoverable_conditions_are_qualitative():
    assert run(project(), scores=dict(GOOD, C03=0))["class"] == "C3_qualitative"


def test_single_cell_fails_bulk_gate():
    r = run(project(library_source="TRANSCRIPTOMIC SINGLE CELL"))
    assert r["class"] == "C3_qualitative" and not r.G3_bulk_short_read


def test_gate_override_marks_mislabelled_single_nucleus():
    r = run(project(), gate_overrides={"G3_bulk_short_read": "fail - 10x data labelled bulk"})
    assert r["class"] == "C3_qualitative"


def test_missing_raw_reads_excludes():
    assert run(project(all_gill_runs_on_s3=False))["class"] == "X_excluded"


def test_invalid_level_is_rejected():
    with pytest.raises(ValueError):
        run(project(), scores=dict(GOOD, C02=7))


def test_missing_criterion_is_rejected():
    s = dict(GOOD)
    del s["C08"]
    with pytest.raises(ValueError):
        run(project(), scores=s)


def test_sample_size_levels():
    assert [screening.sample_size_score(n) for n in (5, 6, 11, 12, 23, 24)] == [0, 1, 1, 2, 2, 3]


def test_repository_curation_is_complete_and_valid():
    projects = pd.read_csv(ROOT / "data/curated/inventory/gill_candidate_projects.tsv", sep="\t")
    curation = yaml.safe_load(open(ROOT / "config/dataset_curation.yaml"))
    scores, catalogue = screening.screen(projects, curation, RUBRIC)
    assert len(scores) == len(projects) == len(catalogue)
    # Region must never be inferred from the submitter alone: datasets without evidence stay Unknown.
    unknown_evidence = catalogue["geographic_evidence"].fillna("").str.startswith("none")
    assert (catalogue.loc[unknown_evidence, "region"] == "Unknown").all()
