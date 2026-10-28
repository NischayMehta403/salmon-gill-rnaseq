import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from sgr import replication  # noqa: E402

_spec = importlib.util.spec_from_file_location("css", ROOT / "workflow/scripts/cross_study_synthesis.py")
css = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(css)


def _fgsea(contrast_id, nes, padj):
    paths = [f"P{i}" for i in range(len(nes))]
    return pd.DataFrame({"pathway": paths, "NES": nes, "padj": padj, "contrast_id": contrast_id})


def test_pair_stats_counts_agreement_among_jointly_significant_pathways():
    fg = pd.concat([_fgsea("A:x", [2.0, 1.5, -1.8, 0.2, -0.1], [0.01, 0.01, 0.01, 0.9, 0.9]),
                    _fgsea("B:y", [1.9, -1.4, -1.7, 0.1, 0.3], [0.01, 0.01, 0.01, 0.9, 0.9])])
    r = css.concordance(fg).iloc[0]
    assert r.pathways_sig_in_both == 3
    assert r.sig_same_direction == 2 and r.sig_opposite_direction == 1
    assert r.shared_opposite_direction == "P1" and not r.same_dataset


def test_theme_pairs_reports_missing_contrasts():
    fg = _fgsea("A:x", [1.0, 2.0, 3.0, 4.0], [0.5] * 4)
    out = css.theme_pairs(fg, [{"theme": "t", "a": "A:x", "b": "B:missing"}])
    assert "not available" in out.rationale.iloc[0]


def test_benchmark_ranks_theme_pair_among_cross_study_pairs():
    rng = np.random.default_rng(7)
    base = rng.normal(size=20)
    fg = pd.concat([_fgsea("A:x", base, [0.5] * 20), _fgsea("B:y", base + rng.normal(0, 0.1, 20), [0.5] * 20),
                    _fgsea("A:z", rng.normal(size=20), [0.5] * 20), _fgsea("C:w", rng.normal(size=20), [0.5] * 20)])
    conc = css.concordance(fg)
    out = css.benchmark(css.theme_pairs(fg, [{"theme": "t", "a": "A:x", "b": "B:y"}]), conc)
    r = out.iloc[0]
    assert r.cross_study_pairs == 5  # 6 pairs, minus A:x vs A:z (same dataset)
    assert r.cross_study_pairs_rho_ge == 1  # the near-identical pair ranks first


def test_region_is_not_estimable_when_constant_within_study():
    s = pd.DataFrame({"dataset": ["d1"] * 3 + ["d2"] * 3 + ["d3"] * 3,
                      "region": ["Norway"] * 3 + ["Scotland"] * 3 + ["Norway"] * 3})
    a = css.aliasing(s)
    assert a["rank_study_only"] == 3 and not a["region_estimable_given_study"]
    s.loc[0, "region"] = "Scotland"  # region now varies inside d1
    assert css.aliasing(s)["region_estimable_given_study"]


def test_replication_counts_at_published_thresholds(tmp_path):
    de = pd.DataFrame({"gene_id": list("abcde"), "padj": [0.001, 0.004, 0.02, 0.001, np.nan],
                       "log2FC_mle": [2.0, -1.5, 3.0, 0.5, 4.0]})
    (tmp_path / "D").mkdir()
    de.to_csv(tmp_path / "D" / "de_c1.tsv.gz", sep="\t", index=False)
    pub = {"D": {"source": "s", "method": "m", "threshold": {"padj": 0.01, "abs_log2fc": 1},
                 "targets": [{"contrast": "c1", "published_contrast": "c1", "degs": 4, "quote": "q"}]}}
    r = replication.compare(pub, tmp_path).iloc[0]
    assert (r.ours_degs, r.ours_up, r.ours_down, r.ours_genes_tested) == (2, 1, 1, 4)
    assert r.ratio_ours_to_published == 0.5


def test_factor_r2_identifies_the_factor_behind_pc1():
    from sgr import dataset_report
    # tank is balanced across groups (2 x and 2 y fish per tank), so it explains none of PC1
    pca = pd.DataFrame({"sample_id": list("abcdefgh"), "PC1": [1.0] * 4 + [-1.0] * 4,
                        "PC2": [0.5, -0.5, 0.2, -0.2, 0.1, -0.1, 0.3, -0.3], "PC3": [0.0] * 7 + [1.0],
                        "group": list("xxxxyyyy"), "tank": list("stststst"), "run": list("12345678")})
    r2 = dataset_report.factor_r2(pca).set_index(["factor", "pc"]).r2
    assert r2[("group", "PC1")] == 1.0 and r2[("tank", "PC1")] == 0.0
    assert "run" not in set(r2.index.get_level_values(0))


def test_depth_check_reports_perfect_agreement_for_scaled_counts():
    from sgr import depth_check
    rng = np.random.default_rng(3)
    full = pd.Series(rng.integers(0, 5000, 400).astype(float), index=[f"g{i}" for i in range(400)])
    r = depth_check.compare(full, full / 4, min_reads=10)
    assert r["pearson_logcpm"] > 0.999
    assert r["genes_ge10_subset"] <= r["genes_ge10_full"]
    assert 0 <= r["share_of_ge10_genes_lost"] < 0.05


def test_tissue_check_flags_a_liver_profile_and_rejects_unknown_markers():
    from sgr import tissue_check
    t2g = pd.DataFrame({"transcript_id": ["t1", "t2", "t3", "t4"], "gene_id": ["alb", "fgb", "nka", "act"],
                        "product": ["serum albumin 1", "fibrinogen beta chain", "Na/K-ATPase", "actin"]})
    genes = tissue_check.panel_genes(t2g, {"liver": ["serum albumin 1", "fibrinogen beta chain"],
                                           "gill": ["Na/K-ATPase"]})
    tpm = pd.DataFrame({"gill_ok": [20.0, 5.0, 3000.0, 1e6], "liver_like": [9e4, 6e4, 30.0, 1e6],
                        "partial": [6e3, 1e3, 1500.0, 1e6]}, index=["alb", "fgb", "nka", "act"])
    d = tissue_check.score(tpm, genes, flag_liver_tpm=10000)
    assert list(d.flag_tissue_identity) == [False, True, True]  # partial: liver panel exceeds gill panel
    assert d.at["liver_like", "liver_panel_tpm"] == 150000.0
    import pytest
    with pytest.raises(ValueError, match="no gene with product"):
        tissue_check.panel_genes(t2g, {"liver": ["hemopexin a"], "gill": ["Na/K-ATPase"]})


def test_analysed_sheet_drops_excluded_samples(tmp_path):
    sheet = tmp_path / "s.tsv"
    pd.DataFrame({"sample_id": ["a", "b", "c"], "run": ["r1", "r2", "r3"]}).to_csv(sheet, sep="\t", index=False)
    spec = {"sample_sheet": str(sheet), "exclude_samples": ["b"]}
    assert list(css.analysed_sheet(spec).sample_id) == ["a", "c"]
    assert len(css.analysed_sheet({"sample_sheet": str(sheet)})) == 3


def test_position_bias_separates_3prime_from_full_length(tmp_path):
    from sgr import position_bias
    head = "@HD\tVN:1.0\n@SQ\tSN:t1\tLN:3000\n@SQ\tSN:short\tLN:500\n"
    rng = np.random.default_rng(5)

    def sam(starts, name):
        body = "".join(f"r{i}\t0\tt1\t{s}\t255\t50M\t*\t0\t0\t*\t*\n" for i, s in enumerate(starts))
        body += "r0\t256\tt1\t10\t255\t50M\t*\t0\t0\t*\t*\n"  # secondary alignment of r0: ignored
        body += "x\t0\tshort\t100\t255\t50M\t*\t0\t0\t*\t*\n"  # transcript < 2 kb: not counted
        (tmp_path / name).write_text(head + body)
        return position_bias.summarise(*position_bias.read_starts(tmp_path / name))

    tag = sam(rng.integers(2600, 2950, 200), "tag.sam")
    full = sam(rng.integers(1, 2950, 200), "full.sam")
    assert tag["profile"] == "3prime" and full["profile"] == "full_length"
    assert tag["reads_on_ge2kb"] == 200 and tag["reads_mapped"] == 201
    assert 0.4 < full["median_relative_start"] < 0.6


def test_theme_markers_reports_both_contrasts(tmp_path):
    for ds, lfc in [("A", 1.0), ("B", 0.5)]:
        (tmp_path / "de" / ds).mkdir(parents=True)
        pd.DataFrame({"gene_id": ["g1", "g2"], "baseMean": [100.0, 50.0], "log2FC_mle": [lfc, -lfc],
                      "padj": [0.01, 0.2]}).to_csv(tmp_path / "de" / ds / "de_x.tsv.gz", sep="\t", index=False)
    products = pd.Series({"g1": "marker one", "g2": "other"})
    out = css.theme_markers(tmp_path, [{"theme": "t", "a": "A:x", "b": "B:x", "marker_products": ["marker one"]}],
                            products)
    assert list(out.contrast) == ["A:x", "B:x"] and set(out.gene_id) == {"g1"}
    assert css.theme_markers(tmp_path, [{"theme": "t", "a": "A:x", "b": "B:x"}], products).empty


def test_dataset_summary_counts_exclusions_and_flags(tmp_path):
    from sgr import dataset_summary
    sheet = tmp_path / "s.tsv"
    pd.DataFrame({"sample_id": ["a", "b", "c"], "run": ["r1", "r2", "r3"], "layout": "PAIRED"}).to_csv(
        sheet, sep="\t", index=False)
    (tmp_path / "qc" / "D").mkdir(parents=True)
    pd.DataFrame({"sample_id": ["a", "b", "c"], "flag_tissue_identity": [False, True, False],
                  "rrna_read_share": [0.01, 0.02, 0.03], "gill_panel_tpm": [3000, 20, 2800]}).to_csv(
        tmp_path / "qc" / "D" / "tissue_identity.tsv", sep="\t", index=False)
    spec = {"id": "D", "bioproject": "P", "sample_sheet": str(sheet), "design": "~ g", "exclude_samples": ["b"]}
    row = dataset_summary.summarise(spec, {"P": {"region": "R", "scores": {"C02": 3}}}, tmp_path,
                                    pd.DataFrame(columns=["dataset"]))
    assert (row["runs"], row["analysed"], row["excluded"], row["runs_flagged_tissue"]) == (3, 2, "b", 1)
    assert row["geo_evidence_C02"] == 3 and row["median_rrna_read_share"] == 0.02


def test_load_fgsea_keeps_only_main_analyses(tmp_path):
    for ds in ["MAIN", "MAIN_sens"]:
        (tmp_path / "enrichment" / ds).mkdir(parents=True)
        pd.DataFrame({"pathway": ["HALLMARK_X"], "NES": [1.0], "padj": [0.01], "contrast": ["a_vs_b"]}).to_csv(
            tmp_path / "enrichment" / ds / "fgsea_a_vs_b__msigdb_v7.5.1_hallmark.tsv.gz", sep="\t", index=False)
    assert set(css.load_fgsea(tmp_path, datasets={"MAIN"}).dataset) == {"MAIN"}
    assert set(css.load_fgsea(tmp_path).dataset) == {"MAIN", "MAIN_sens"}


def test_variant_pairs_reads_any_enrichment_root(tmp_path):
    for root, ds, nes in [("enrichment", "A", [1.0, 2.0, -1.0, 0.5]), ("enrichment_mean_collapse", "B", [1.1, 2.1, -0.9, 0.4])]:
        (tmp_path / root / ds).mkdir(parents=True)
        pd.DataFrame({"pathway": ["p1", "p2", "p3", "p4"], "NES": nes, "padj": [0.01, 0.01, 0.01, 0.5]}).to_csv(
            tmp_path / root / ds / "fgsea_x__msigdb_v7.5.1_hallmark.tsv.gz", sep="\t", index=False)
    (tmp_path / "enrichment_mean_collapse" / "A").mkdir()
    (tmp_path / "enrichment" / "A" / "fgsea_x__msigdb_v7.5.1_hallmark.tsv.gz").rename(
        tmp_path / "enrichment_mean_collapse" / "A" / "fgsea_x__msigdb_v7.5.1_hallmark.tsv.gz")
    v = css.variant_pairs(tmp_path, [{"theme": "t", "variant": "mc", "root": "enrichment_mean_collapse", "a": "A:x", "b": "B:x"},
                                     {"theme": "t", "variant": "missing", "a": "A:x", "b": "B:x"}])
    assert list(v.variant) == ["mc"]
    assert v.iloc[0].sig_same_direction == 3 and v.iloc[0].spearman_rho_nes == 1.0
