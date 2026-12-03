"""Unit tests for the phase-2b modules: cell-type partitioning (D-030) and the mixture test (D-029)."""
import gzip

import numpy as np
import pandas as pd
import pytest

from sgr import cell_partition as cp


def test_sample_names_give_state_and_fish():
    assert cp.sample_info("GSM5077828_T4-1.csv.gz") == {"gsm": "GSM5077828", "state": "T4", "fish": 1,
                                                        "sample": "T4-1"}


def test_gene_map_goes_through_geneid_and_drops_ambiguous_names(tmp_path):
    gtf = tmp_path / "g.gtf.gz"
    with gzip.open(gtf, "wt") as fh:
        for gid, geneid in [("lck", 1), ("lck_1", 2), ("abc", 3), ("abc_dup", 3), ("xyz", 4)]:
            fh.write(f'chr1\tRefSeq\tgene\t1\t10\t.\t+\t.\tgene_id "{gid}"; db_xref "GeneID:{geneid}"; '
                     f'gene_biotype "protein_coding";\n')
    ft = tmp_path / "ft.txt.gz"
    pd.DataFrame({"# feature": ["gene"] * 5, "symbol": ["lck", "lck.2", "abc", "xyz", "xyz"],
                  "GeneID": ["1", "2", "3", "4", "5"], "name": ["", "", "", "", ""]}).to_csv(
        ft, sep="\t", index=False, compression="gzip")
    m = cp.gene_map(cp.gtf_genes(gtf), ft)
    # lck_1 becomes lck-1 (Seurat); GeneID 3 has two atlas names; symbol xyz has two GeneIDs
    assert dict(zip(m.atlas_name, m.symbol)) == {"lck": "lck", "lck-1": "lck.2"}


def test_composition_lfc_follows_the_cluster_shares():
    mu = pd.DataFrame({"iono": [10.0, 0.0, 5.0], "pvc": [0.0, 10.0, 5.0]}, index=["a", "b", "c"])
    before = pd.Series({"iono": 0.1, "pvc": 0.9})
    after = pd.Series({"iono": 0.2, "pvc": 0.8})
    lfc = cp.composition_lfc(mu, before, after, pseudo=0)
    assert lfc["a"] == pytest.approx(1.0)                     # ionocyte gene doubles with its cells
    assert lfc["b"] == pytest.approx(np.log2(8 / 9))
    assert lfc["c"] == pytest.approx(0.0)                     # evenly expressed gene does not move


def test_ionocyte_clusters_and_proportions():
    score = pd.Series({"0": 0.1, "1": 2.0, "2": 1.2, "3": 0.9})
    assert cp.ionocyte_clusters(score) == ["1", "2"]
    obs = pd.DataFrame({"sample": ["T1-1"] * 3 + ["T1-2"] * 2, "cluster": ["0", "1", "1", "0", "9"]})
    prop = cp.proportions(obs, ["0", "1"])
    assert prop.loc["T1-1"].tolist() == pytest.approx([1 / 3, 2 / 3])
    assert prop.loc["T1-2"].tolist() == pytest.approx([1.0, 0.0])   # cluster 9 is not used


def test_row_pearson_and_partial_spearman():
    rng = np.random.default_rng(3)
    a = rng.normal(size=(50, 8))
    assert np.allclose(cp.row_pearson(a, 2 * a + 1), 1.0)
    z = rng.normal(size=2000)
    x = z + rng.normal(size=2000)
    y = z + rng.normal(size=2000)
    r_raw, _, _ = cp.partial_spearman(x, y, rng.normal(size=(2000, 1)))
    r_partial, p, n = cp.partial_spearman(x, y, z[:, None])
    assert r_raw > 0.4 and abs(r_partial) < 0.06 and n == 2000 and p > 0.001


def test_bootstrap_share_brackets_the_share():
    flags = np.array([True] * 30 + [False] * 70)
    lo, hi = cp.bootstrap_share(flags, 500, np.random.default_rng(1))
    assert lo < 0.3 < hi and hi - lo < 0.25


# ---------------------------------------------------------------------------- mixture test (D-029)

from sgr import mixture  # noqa: E402


def _reads(p, depth, rng):
    n = np.full(len(p), depth, dtype=float)
    return rng.binomial(n.astype(int), p).astype(float), n


def test_mixture_fit_recovers_the_three_situations():
    rng = np.random.default_rng(11)
    sites = 3000
    # Y is X: only errors (0.5%)
    z = rng.choice([0.0, 0.5, 1.0], size=sites, p=[0.6, 0.3, 0.1])
    # a different fish: het at 30% and hom at 10% of the sites where X is homozygous
    k, n = _reads(np.where(z == 0, 0.004, np.where(z == 0.5, 0.5, 0.996)), 60, rng)
    h, g = mixture.calibrate(k, n)
    assert h == pytest.approx(0.3, abs=0.03) and g == pytest.approx(0.1, abs=0.02)
    other = mixture.fit(k, n, h, g)
    assert mixture.classify(other) == "different fish" and other["foreign_weight"] > 0.3
    # Y is X: only errors (0.5%)
    k, n = _reads(np.full(sites, 0.005), 60, rng)
    same = mixture.fit(k, n, h, g)
    assert mixture.classify(same) == "same fish, clean" and same["alpha_ci95"][1] < 0.03
    # Y = 80% X + 20% of a second fish
    z2 = rng.choice([0.0, 0.5, 1.0], size=sites, p=[0.6, 0.3, 0.1])
    k, n = _reads(0.2 * z2 + 0.004, 60, rng)
    mixed = mixture.fit(k, n, h, g)
    assert mixture.classify(mixed) == "same fish with a second fish mixed in"
    assert 0.17 <= mixed["alpha"] <= 0.23 and mixed["alpha_ci95"][0] > 0.03


def test_informative_sites_use_both_homozygous_states():
    ref_x = np.array([30, 0, 15, 30, 40])
    alt_x = np.array([0, 30, 15, 0, 0])
    ref_y = np.array([25, 3, 10, 5, 40])
    alt_y = np.array([5, 27, 10, 25, 0])
    keep = np.array([True, True, True, True, False])
    k, n = mixture.informative(ref_x, alt_x, ref_y, alt_y, keep)
    # site 1: X hom-ref, Y has 5 alt reads; site 2: X hom-alt, Y has 3 ref reads; site 3: X het;
    # site 4: X hom-ref, Y mostly alt; site 5 is excluded as a paralogue
    assert k.tolist() == [5.0, 25.0, 3.0] and n.tolist() == [30.0, 30.0, 30.0]


def _fish(p, rng):
    return rng.binomial(1, p) + rng.binomial(1, p)


def _counts(gt, depth, rng):
    """Reference and alternative read counts of a fish with genotypes ``gt`` (alt copies)."""
    alt = rng.binomial(depth, np.clip(gt / 2, 0.003, 0.997))
    return depth - alt, alt


def test_the_second_fish_is_identified_and_an_absent_one_is_not():
    rng = np.random.default_rng(21)
    sites = 1500
    p = rng.uniform(0.02, 0.5, sites)
    x_gt, z_gt = _fish(p, rng), _fish(p, rng)
    others = [_fish(p, rng) for _ in range(3)]
    depth = np.full(sites, 40)
    x = _counts(x_gt, depth, rng)
    keep = np.ones(sites, dtype=bool)
    # the mixed library: 80% X, 20% Z
    y_alt = rng.binomial(depth, np.clip(0.8 * x_gt / 2 + 0.2 * z_gt / 2, 0.003, 0.997))
    y = (depth - y_alt, y_alt)
    idx, other_is_alt, k, n = mixture.informative_sites(*x, *y, keep)
    cands = {f"o{i}": _counts(gt, depth, rng) for i, gt in enumerate(others)}
    h, g = 0.25, 0.05
    with_z = mixture.score_candidates(k, n, idx, other_is_alt, {**cands, "z": _counts(z_gt, depth, rng)}, h, g)
    assert mixture.decide(with_z) == "z"
    top = with_z.iloc[0]
    assert 0.15 <= top.alpha <= 0.25 and top.llr > 20 and with_z.llr.iloc[1] < 0
    without_z = mixture.score_candidates(k, n, idx, other_is_alt, cands, h, g)
    assert mixture.decide(without_z) is None
