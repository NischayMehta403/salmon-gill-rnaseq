import json
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from sgr import inventory, qc, sample_maps  # noqa: E402


def test_disease_name_does_not_make_a_sample_gill():
    head_kidney = {"tissue_sam_ss_dpl145": ["head kidney"], "disease_state_sam": ["amoebic gill disease"]}
    assert inventory.gill_hits(head_kidney) == {}
    assert inventory.gill_mentions_elsewhere(head_kidney)


@pytest.mark.parametrize("attrs", [
    {"tissue_sam_ss_dpl145": ["Gills"]},
    {"organism_part_sam": ["gill filament"]},
    {"source_name_sam": ["Atlantic salmon Gill"]},
    {"tissue_type_sam_s_dpl410": "gill arch"},
])
def test_tissue_fields_detect_gill(attrs):
    assert inventory.gill_hits(attrs)


def test_talbot_match_requires_one_to_one(monkeypatch):
    table = pd.DataFrame({"dpi": [0, 4], "fish": [1, 1], "raw_read_pairs": [100, 200],
                          "paper_sample": ["0dpi_F1", "4dpi_F1"]})
    monkeypatch.setattr(sample_maps, "talbot_table_s1", lambda: table)
    inv = pd.DataFrame({"bioproject": ["PRJNA745995"] * 2, "acc": ["SRR1", "SRR2"], "spots": [100.0, 200.0]})
    m = sample_maps.match_talbot(inv)
    assert dict(zip(m.run, m.paper_sample)) == {"SRR1": "0dpi_F1", "SRR2": "4dpi_F1"}
    inv_bad = inv.assign(spots=[100.0, 999.0])
    with pytest.raises(ValueError):
        sample_maps.match_talbot(inv_bad)


def test_qc_summary_flags(tmp_path):
    for run, mapped in (("R1", 92.0), ("R2", 41.0)):
        d = tmp_path / "salmon" / run / "aux_info"
        d.mkdir(parents=True)
        (d / "meta_info.json").write_text(json.dumps({"num_processed": 1000, "num_mapped": int(mapped * 10),
                                                      "percent_mapped": mapped, "salmon_version": "2.8.0"}))
        (d.parent / "lib_format_counts.json").write_text(json.dumps({"expected_format": "IU"}))
        f = tmp_path / "fastp"
        f.mkdir(exist_ok=True)
        (f / f"{run}.fastp.json").write_text(json.dumps({"summary": {
            "before_filtering": {"total_reads": 2000, "q30_rate": 0.9, "gc_content": 0.5},
            "after_filtering": {"total_reads": 1900, "q30_rate": 0.92, "gc_content": 0.5}}}))
    sheet = tmp_path / "sheet.tsv"
    pd.DataFrame({"sample_id": ["a", "b"], "run": ["R1", "R2"]}).to_csv(sheet, sep="\t", index=False)
    d = qc.summarise(sheet, tmp_path / "salmon", tmp_path / "fastp")
    assert list(d.flag_low_mapping) == [False, True]
    assert d.fraction_removed.round(3).tolist() == [0.05, 0.05]
