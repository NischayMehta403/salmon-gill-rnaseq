"""Smoke test: every results figure renders from minimal synthetic inputs."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from sgr import result_figures  # noqa: E402


def _fake_results(root: Path) -> dict:
    rng = np.random.default_rng(0)
    synth = {"alpha": 0.05, "collection": "msigdb_v7.5.1_hallmark",
             "datasets": [{"id": "D1", "label": "Region A · theme (D1)", "short": "A\ntheme"},
                          {"id": "D2", "label": "Region B · theme (D2)", "short": "B\ntheme"}],
             "theme_pairs": [{"theme": "t", "a": "D1:x_vs_y", "b": "D2:x_vs_y"}]}
    paths = [f"HALLMARK_P{i}" for i in range(20)]
    fg = []
    for d in ("D1", "D2"):
        for sub in ("qc", "de"):
            (root / sub / d).mkdir(parents=True)
        n = 8
        pd.DataFrame({"sample_id": [f"s{i}" for i in range(n)], "salmon_percent_mapped": rng.normal(85, 3, n),
                      "reads_after_filter": rng.normal(5.9e6, 1e5, n), "flag_low_mapping": [True] + [False] * 7}
                     ).to_csv(root / "qc" / d / "qc_summary.tsv", sep="\t", index=False)
        pd.DataFrame({"sample_id": [f"s{i}" for i in range(n)], "PC1": rng.normal(0, 5, n), "PC2": rng.normal(0, 2, n),
                      "group": ["x", "y"] * 4}).to_csv(root / "de" / d / "pca_vst_top2000.tsv", sep="\t", index=False)
        pd.DataFrame({"pc": ["PC1", "PC2"], "percent_variance": [40.0, 20.0]}).to_csv(
            root / "de" / d / "pca_variance.tsv", sep="\t", index=False)
        pd.DataFrame({"contrast": ["x_vs_y"], "factor": ["group"], "numerator": ["x"], "denominator": ["y"],
                      "n_numerator": [3], "n_denominator": [3], "up": [10], "down": [5]}).to_csv(root / "de" / d / "de_summary.tsv", sep="\t", index=False)
        fg.append(pd.DataFrame({"pathway": [p.replace("HALLMARK_", "") for p in paths], "NES": rng.normal(0, 1.5, 20),
                                "padj": rng.uniform(0, 0.2, 20), "dataset": d, "contrast": "x_vs_y",
                                "contrast_id": f"{d}:x_vs_y"}))
    (root / "synthesis").mkdir()
    pd.concat(fg).to_csv(root / "synthesis" / "hallmark_fgsea_all_contrasts.tsv", sep="\t", index=False)
    pd.DataFrame({"theme": ["t"], "contrast_a": ["D1:x_vs_y"], "contrast_b": ["D2:x_vs_y"], "pathways_compared": [20],
                  "spearman_rho_nes": [0.1], "cross_study_pairs": [1], "cross_study_pairs_rho_ge": [1]}).to_csv(root / "synthesis" / "theme_pairs.tsv", sep="\t", index=False)
    pd.DataFrame({"pc": ["PC1", "PC2"], "percent_variance": [50.0, 20.0], "r2_study": [0.8, 0.3],
                  "r2_condition_within_study_added": [0.1, 0.3], "genes_shared": [1000, 1000], "genes_used": [500, 500]}
                 ).to_csv(root / "synthesis" / "merged_pca_variance_partition.tsv", sep="\t", index=False)
    pd.DataFrame({"sample": range(16), "PC1": rng.normal(0, 1, 16), "PC2": rng.normal(0, 1, 16),
                  "dataset": ["D1"] * 8 + ["D2"] * 8}).to_csv(root / "synthesis" / "merged_pca_samples.tsv", sep="\t", index=False)
    return synth


def test_all_result_figures_render(tmp_path):
    synth = _fake_results(tmp_path / "results")
    (tmp_path / "synthesis.yaml").write_text(yaml.safe_dump(synth, allow_unicode=True))
    result_figures.main(["--results", str(tmp_path / "results"), "--synthesis", str(tmp_path / "synthesis.yaml"),
                         "--outdir", str(tmp_path / "figs")])
    pngs = sorted(p.name for p in (tmp_path / "figs").glob("*.png"))
    assert len(pngs) == 6, pngs
    for p in (tmp_path / "figs").glob("*.png"):
        assert p.with_suffix(".tsv").exists()
