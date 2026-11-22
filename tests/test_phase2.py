"""Unit tests for the phase-2 modules: genotypes, duplicate check, ohnologues, record checks."""
import gzip
import hashlib

import numpy as np
import pandas as pd
import pytest

from sgr import duplicate_check, external_checks, genotype, ohnologues, records


# ---------------------------------------------------------------------------- genotype

def _person(p, rng):
    return rng.binomial(1, p) + rng.binomial(1, p)


def test_call_genotypes_thresholds():
    ref = np.array([10, 5, 0, 9, 3, 16, 1, 0])
    alt = np.array([0, 5, 10, 2, 0, 3, 19, 0])
    # 0.18 and 0.16 lie between the homozygous and heterozygous bands; depth 3 and 0 are too low
    assert genotype.call_genotypes(ref, alt).tolist() == [0, 1, 2, -1, -1, -1, 2, -1]


def test_king_robust_recovers_known_relationships():
    rng = np.random.default_rng(1)
    p = rng.uniform(0.1, 0.9, 20000)
    mother, father, stranger = _person(p, rng), _person(p, rng), _person(p, rng)
    child = lambda: rng.binomial(1, mother / 2) + rng.binomial(1, father / 2)   # noqa: E731
    g = np.array([mother, mother, father, stranger, child(), child()], dtype=np.int8)
    g[1, :500] = -1                       # missing calls must not lower the duplicate's kinship
    k, shared = genotype.king_robust(g)
    assert k[0, 1] == pytest.approx(0.5)
    assert shared[0, 1] == 19500
    assert abs(k[0, 3]) < 0.03            # unrelated
    assert k[0, 4] == pytest.approx(0.25, abs=0.03)   # parent and child
    assert k[4, 5] == pytest.approx(0.25, abs=0.04)   # full sibs
    d = genotype.discordance(g)
    assert d[0, 1] == 0 and d[0, 3] > 0.4


def test_site_filter_drops_fixed_heterozygous_sites():
    g = np.array([[0, 1, 1, -1], [2, 1, 1, -1], [0, 1, 0, -1], [2, 1, 2, 0]], dtype=np.int8)
    f = genotype.site_filter(g, np.array(["A", "A", "B", "B"]))
    assert f["pass"].tolist() == [True, False, True, False]   # site 2 all het, site 4 mostly missing


def test_pca_and_ancestry_separate_two_lineages():
    rng = np.random.default_rng(2)
    n_sites = 3000
    p_eu = rng.uniform(0.05, 0.95, n_sites)
    p_na = p_eu.copy()
    fixed = rng.choice(n_sites, 600, replace=False)      # lineage-diagnostic sites
    p_eu[fixed], p_na[fixed] = 0.02, 0.98
    eu = np.array([_person(p_eu, rng) for _ in range(12)])
    na1 = np.array([_person(p_na, rng) for _ in range(8)])
    na2 = np.array([_person(p_na, rng) for _ in range(8)])
    test_na = np.array([_person(p_na, rng) for _ in range(4)])
    test_eu = np.array([_person(p_eu, rng) for _ in range(4)])
    g = np.vstack([eu, na1, na2, test_na, test_eu]).astype(np.int8)
    fit = np.ones(len(g), dtype=bool)
    fit[-8:] = False                                       # the test fish are projected only
    scores, evr = genotype.pca(g, fit)
    pc1 = scores[:, 0]
    assert (pc1[:12].max() < pc1[12:28].min()) or (pc1[:12].min() > pc1[12:28].max())
    assert np.sign(pc1[28:32].mean()) == np.sign(pc1[12:28].mean())
    assert np.sign(pc1[32:].mean()) == np.sign(pc1[:12].mean())
    idx, diag = genotype.ancestry_index(g, [np.arange(12, 20), np.arange(20, 28)], np.arange(12))
    assert 500 <= diag.sum() <= 700
    assert idx[28:32].min() > 0.9 and idx[32:].max() < 0.1


def _two_dataset_panel(rng, n_sites=600, per_dataset=6):
    """Dataset A is called only at the first half of the sites and dataset B only at the
    second half, so no site passes a call-rate filter applied to both datasets at once."""
    p = rng.uniform(0.1, 0.9, n_sites)
    g = np.array([_person(p, rng) for _ in range(2 * per_dataset)], dtype=np.int8)
    g[1] = g[0]                                   # A: runs 0 and 1 are one fish
    g[:per_dataset, n_sites // 2:] = -1
    g[per_dataset:, :n_sites // 2] = -1
    runs = pd.DataFrame({"dataset": ["A"] * per_dataset + ["B"] * per_dataset,
                         "run": [f"R{i}" for i in range(2 * per_dataset)],
                         "sample_id": [f"S{i}" for i in range(2 * per_dataset)]})
    return g, runs


def test_identity_within_datasets_uses_each_datasets_own_sites():
    rng = np.random.default_rng(5)
    g, runs = _two_dataset_panel(rng)
    assert not genotype.site_filter(g, runs.dataset.to_numpy())["pass"].any()
    keep = np.ones(g.shape[1], dtype=bool)
    pairs, n_sites = genotype.identity_within_datasets(g, runs, set(), keep)
    assert n_sites == {"A": 300, "B": 300}
    assert len(pairs) == 2 * 15 and (pairs.shared_sites == 300).all()
    same = pairs[pairs.relation == "same individual"]
    assert same[["run_a", "run_b"]].values.tolist() == [["R0", "R1"]]
    assert not same.labelled_same_fish.any()
    labelled, _ = genotype.identity_within_datasets(g, runs, {frozenset(("R0", "R1"))}, keep)
    assert labelled.labelled_same_fish.sum() == 1


def test_identity_across_datasets_finds_one_fish_in_two_studies():
    rng = np.random.default_rng(6)
    p = rng.uniform(0.1, 0.9, 800)
    g = np.array([_person(p, rng) for _ in range(10)], dtype=np.int8)
    g[7] = g[2]                                   # run 2 of A is run 7 of B
    g[7, :100] = -1
    runs = pd.DataFrame({"dataset": ["A"] * 5 + ["B"] * 5, "run": [f"R{i}" for i in range(10)],
                         "sample_id": [f"S{i}" for i in range(10)]})
    t = genotype.identity_across_datasets(g, runs, np.ones(800, dtype=bool))
    row = t.iloc[0]
    assert (row.dataset_a, row.dataset_b, row.pairs, row.pairs_enough_sites) == ("A", "B", 25, 25)
    assert row.same_individual_pairs == 1 and row.kinship_max == pytest.approx(0.5)


def test_genetic_individuals_joins_chains_of_duplicates():
    runs = pd.DataFrame({"run": ["r1", "r2", "r3", "r4"]})
    pairs = pd.DataFrame({"run_a": ["r1", "r2", "r3"], "run_b": ["r2", "r3", "r4"],
                          "kinship": [0.48, 0.45, 0.10]})
    assert genotype.genetic_individuals(runs, pairs, 0.43).tolist() == [True, False, False, True]


def test_hudson_fst_limits():
    rng = np.random.default_rng(7)
    p = rng.uniform(0.1, 0.9, 20000)
    g = np.array([_person(p, rng) for _ in range(60)], dtype=np.int8)
    assert abs(genotype.hudson_fst(g, np.arange(30), np.arange(30, 60))) < 0.01
    fixed = np.vstack([np.zeros((5, 50)), np.full((5, 50), 2)]).astype(np.int8)
    assert genotype.hudson_fst(fixed, np.arange(5), np.arange(5, 10)) == pytest.approx(1.0)


def test_ambiguous_share_counts_fractions_between_the_bands():
    ref = np.array([[20, 10, 15, 2, 9]])
    alt = np.array([[0, 10, 4, 6, 1]])          # 0, 0.5, 0.21 (gap), depth 8 at 0.75 (edge), 0.1 (edge)
    share = genotype.ambiguous_share(ref, alt, np.ones(5, dtype=bool))
    assert share.tolist() == [pytest.approx(1 / 5)]


def test_theme_pairs_are_marked_same_or_cross_lineage():
    lineage = pd.DataFrame({"dataset": ["A", "B", "C"],
                            "role": ["anchor: European", "predicted: european", "predicted: none"],
                            "call": ["anchor", "European-like", "North American-like"]})
    synth = {"datasets": [{"id": "A", "label": "a"}, {"id": "B", "label": "b"}, {"id": "C", "label": "c"}],
             "theme_pairs": [{"theme": "t1", "a": "A:x", "b": "B:y"}, {"theme": "t2", "a": "A:x", "b": "C:z"}]}
    fst = pd.DataFrame({"dataset_a": ["A", "A"], "dataset_b": ["B", "C"], "fst": [0.1, 0.5]})
    t = genotype.theme_pair_lineage(synth, lineage, fst)
    assert t.pair.tolist() == ["same lineage", "cross-lineage"]
    assert t.lineage_b.tolist() == ["European", "North American"] and t.fst.tolist() == [0.1, 0.5]


def test_leave_one_out_variants_and_comparison(tmp_path):
    sheet = tmp_path / "sheet.tsv"
    pd.DataFrame({"sample_id": ["c1", "c2", "c3", "t1", "x1"], "group": ["C", "C", "C", "T", "C"]}
                 ).to_csv(sheet, sep="\t", index=False)
    spec = {"id": "D", "sample_sheet": str(sheet), "exclude_samples": ["x1"]}
    assert duplicate_check.variants(spec, "group", "C") == ["c1", "c2", "c3"]
    v = duplicate_check.variant_spec(spec, "c2")
    assert v["id"] == "D_drop_c2" and v["exclude_samples"] == ["x1", "c2"] and spec["exclude_samples"] == ["x1"]
    primary = pd.DataFrame({"gene_id": list("abcd"), "padj": [0.01, 0.02, 0.5, 0.9],
                            "log2FC_apeglm": [2.0, 1.0, 0.1, -0.5]})
    variant = pd.DataFrame({"gene_id": list("abce"), "padj": [0.01, 0.2, 0.03, 0.9],
                            "log2FC_apeglm": [1.8, 0.9, 0.2, 3.0]})
    c = duplicate_check.compare_tables(primary, variant)
    assert (c["degs"], c["degs_primary"], c["shared_degs"]) == (2, 2, 1)
    assert c["share_primary_retained"] == 0.5 and c["spearman_lfc"] == pytest.approx(1.0)


def test_mito_consensus_and_clades(tmp_path):
    base = "ACGT" * 50

    def write(name, seq, depth=40, drop=()):
        lines = []
        for i, b in enumerate(seq, start=1):
            if i in drop:
                continue
            ref = base[i - 1]
            lines.append(f"{i}\t{ref}\t<*>\t{depth},0" if b == ref else f"{i}\t{ref}\t{b},<*>\t0,{depth},0")
        (tmp_path / name).write_text("\n".join(lines) + "\n")
        return genotype.mito_consensus(tmp_path / name, len(base))

    other = list(base)
    for i in range(0, 200, 10):
        other[i] = "A" if other[i] != "A" else "C"
    a1 = write("a1.tsv", base)
    a2 = write("a2.tsv", base, drop=range(1, 11))          # ten uncovered positions
    b1 = write("b1.tsv", "".join(other))
    b2 = write("b2.tsv", "".join(other))
    low = write("low.tsv", base, depth=5)                  # below the depth threshold
    assert (a2[:10] == "N").all() and (low == "N").all()
    clade, hap, core = genotype.mito_clades(np.array([a1, a2, b1, b2, low]))
    assert clade[0] == clade[1] and clade[2] == clade[3] and clade[0] != clade[2]
    assert clade[4] == -1 and hap[2] == hap[3] and hap[0] != hap[2]


def test_run_list_gives_equal_sequence_and_marks_panel(tmp_path):
    sheet = pd.DataFrame({"sample_id": list("abcde"), "run": [f"R{i}" for i in range(5)],
                          "layout": "PAIRED", "read_length": [300, 300, None, 300, 300],
                          "spots": [5e6, 4e5, 5e6, None, 5e6]})
    path = tmp_path / "D.tsv"
    sheet.to_csv(path, sep="\t", index=False)
    r = genotype.run_list({"D": path}, 3e8, 2)
    assert r.spots.tolist() == [1000000, 400000, 1000000, 1000000, 1000000]   # capped; filled; uncapped
    assert r.panel.tolist() == [1, 1, 0, 0, 0]


# ---------------------------------------------------------------------------- ohnologues

def _hits(rows):
    cols = ohnologues.M8
    return pd.DataFrame([dict(zip(cols, r + (0,) * (len(cols) - len(r)))) for r in rows])


def test_ss4r_rule_needs_same_pike_hit_and_closer_copies():
    genes = pd.DataFrame({"gene": list("abcdef"), "product": "p", "start": range(6)})
    anchors = pd.DataFrame({"block": 0, "chr_a": "ss01", "chr_b": "ss02",
                            "gene_a": ["a", "c", "e", "a"], "gene_b": ["b", "d", "f", "d"]})
    self_hits = _hits([("a", "b", 95.0, 0, 0, 0, 0, 0, 0, 0, 0, 900.0),
                       ("c", "d", 70.0, 0, 0, 0, 0, 0, 0, 0, 0, 500.0),
                       ("e", "f", 96.0, 0, 0, 0, 0, 0, 0, 0, 0, 800.0),
                       ("a", "d", 60.0, 0, 0, 0, 0, 0, 0, 0, 0, 300.0)])
    pike = _hits([("a", "pike|x", 85.0, 0, 0, 0, 0, 0, 0, 0, 0, 700.0),
                  ("b", "pike|x", 86.0, 0, 0, 0, 0, 0, 0, 0, 0, 710.0),
                  ("c", "pike|y", 88.0, 0, 0, 0, 0, 0, 0, 0, 0, 720.0),   # older duplicate:
                  ("d", "pike|y", 87.0, 0, 0, 0, 0, 0, 0, 0, 0, 715.0),   # closer to pike
                  ("e", "pike|z", 80.0, 0, 0, 0, 0, 0, 0, 0, 0, 600.0),
                  ("f", "pike|w", 81.0, 0, 0, 0, 0, 0, 0, 0, 0, 610.0)])  # different pike hits
    p = ohnologues.ss4r_pairs(anchors, self_hits, pike, genes).set_index("gene_a")
    assert set(p.index) == {"a", "c", "e"}          # a-d loses: both genes already paired
    assert p.ss4r.to_dict() == {"a": True, "c": False, "e": False}


def test_profile_correlation_matches_numpy_and_respects_minimum():
    rng = np.random.default_rng(3)
    a, b = rng.normal(size=(4, 24)), rng.normal(size=(4, 24))
    b[3, :14] = np.nan                               # only ten usable contrasts
    r = ohnologues.profile_correlation(a, b)
    assert np.allclose(r[:3], [np.corrcoef(a[i], b[i])[0, 1] for i in range(3)])
    assert np.isnan(r[3])


def test_swap_test_detects_shared_copy_differences_only():
    rng = np.random.default_rng(4)
    n = 2000
    noise1, noise2 = rng.normal(0, 1, n), rng.normal(0, 1, n)
    null = ohnologues.swap_test(noise1, noise2, 999, rng)
    assert abs(null["rho"]) < 0.06 and null["p_two_sided"] > 0.01
    shared = rng.normal(0, 0.7, n)                   # a copy difference present in both studies
    alt = ohnologues.swap_test(noise1 + shared, noise2 + shared, 999, rng)
    assert alt["rho"] > 0.2 and alt["p_two_sided"] == pytest.approx(0.001)
    flipped = ohnologues.swap_test(noise1 + shared, noise2 - shared, 999, rng)
    assert flipped["rho"] < -0.2 and flipped["p_two_sided"] == pytest.approx(0.001)


def test_simulated_reads_have_the_stated_layout():
    rng = np.random.default_rng(5)
    seq = "".join(rng.choice(list("ACGT"), 1200))
    r1, r2 = ohnologues.simulate_reads({"g": seq, "tiny": "ACGT" * 20}, "pe150", 20, rng, error=0)
    assert len(r1) == len(r2) == 20                 # the 80 nt sequence gives no pairs
    first, mate = r1[0].split("\n")[1], r2[0].split("\n")[1]
    assert first in seq and len(first) == len(mate) == 150
    assert mate.translate(str.maketrans("ACGT", "TGCA"))[::-1] in seq
    tags, none = ohnologues.simulate_reads({"g": seq}, "tag101", 50, rng, error=0)
    assert none is None
    assert all(seq.index(t.split("\n")[1]) >= len(seq) - 500 for t in tags)


def test_cross_assignment_share(tmp_path):
    q = pd.DataFrame({"Name": ["t1", "t2", "t3"], "NumReads": [90.0, 10.0, 50.0]})
    q.to_csv(tmp_path / "quant.sf", sep="\t", index=False)
    t2g = pd.Series({"t1": "A", "t2": "B", "t3": "C"})
    c = ohnologues.cross_assignment(tmp_path / "quant.sf", t2g, pd.Series(["A", "C"]), pd.Series(["B", "D"]))
    assert c.cross_share.tolist() == [0.1, 0.0]


# ---------------------------------------------------------------------------- records

SOFT = """^SAMPLE = GSM1
!Sample_title = Gill AGD fish 2 (T5_GAGD2)
!Sample_characteristics_ch1 = days post infection (dpi): 7
!Sample_relation = BioSample: https://www.ncbi.nlm.nih.gov/biosample/SAMN1
!Sample_relation = SRA: https://www.ncbi.nlm.nih.gov/sra?term=SRX1
^SAMPLE = GSM2
!Sample_title = Gill control fish 1 (T0_GCRL1)
!Sample_characteristics_ch1 = days post infection (dpi): 0
!Sample_relation = BioSample: https://www.ncbi.nlm.nih.gov/biosample/SAMN2
"""


def test_geo_sample_records_are_parsed():
    s = records.geo_samples(SOFT)
    assert [x["gsm"] for x in s] == ["GSM1", "GSM2"]
    assert [x["biosample"] for x in s] == ["SAMN1", "SAMN2"]
    assert s[0]["characteristics_ch1"] == ["days post infection (dpi): 7"]


def test_label_comparison_counts_matches_conflicts_and_gaps():
    sheet = pd.DataFrame({"sample_id": ["s1", "s2", "s3"], "biosample": ["SAMN1", "SAMN2", "SAMN9"],
                          "dpi": ["d07", "d04", "d00"]})
    res = records.compare(sheet, {"SAMN1": ("d07",), "SAMN2": ("d00",)}, ["dpi"], "biosample")
    assert (res["samples"], res["identical"], res["conflicts"], res["not_in_record"]) == (3, 1, 1, 1)
    assert "s2" in res["detail"] and "s3" in res["detail"]


def test_clean_joins_words_broken_by_a_pdf():
    assert records.clean("biopro­\nject/PRJNA852873 and Mach-\nrihanish") == \
        "bioproject/PRJNA852873 and Machrihanish"


def test_refseq_release_check_counts_duplicate_sequences(tmp_path):
    seqs = {"XM_1.1": "ACGTACGT", "XM_2.2": "GGGGCCCC", "XR_3.1": "ACGTACGT", "NM_4.1": "TTTTAAAA"}
    with gzip.open(tmp_path / "rna.fna.gz", "wt") as fh:
        for acc, seq in seqs.items():
            fh.write(f">{acc} PREDICTED: Salmo salar thing (g{acc[3]}), rRNA\n{seq}\n")
    md5 = lambda s: hashlib.md5(s.encode()).hexdigest()     # noqa: E731
    pd.DataFrame({"accession": ["XM_1.1", "XM_2.1", "NM_9.1"],
                  "seq_md5": [md5("ACGTACGT"), md5("GGGGCCCC"), md5("AAAA")]}).to_csv(
        tmp_path / "manifest.tsv", sep="\t", index=False)
    r = external_checks.refseq_release_check(tmp_path / "manifest.tsv", tmp_path / "rna.fna.gz", "test")
    assert r["same_accession_and_version"] == 1 and r["of_which_identical_sequence"] == 1
    assert r["same_accession_other_version"] == 1
    assert r["official_accessions_absent_from_reference"] == 2      # XR_3 and NM_4
    assert r["of_which_identical_to_a_reference_sequence"] == 1     # XR_3 duplicates XM_1
    assert r["reference_accessions_absent_from_official"] == 2


# ---------------------------------------------------------------------------- lesion signature

def test_signature_sets_are_signed_and_capped():
    from sgr import lesion_signature as ls
    rng = np.random.default_rng(6)
    de = pd.DataFrame({"padj": rng.uniform(0, 0.1, 300), "log2FC_apeglm": rng.normal(0, 2, 300)},
                      index=[f"g{i}" for i in range(300)])
    de["stat"] = de.log2FC_apeglm * rng.uniform(1, 3, 300)
    s = ls.signature(de, 0.05, 1, 20)
    up, down = s[s.set == "up"], s[s.set == "down"]
    assert len(up) == len(down) == 20
    assert (up.log2FC_apeglm >= 1).all() and (down.log2FC_apeglm <= -1).all()
    kept = de[(de.padj < 0.05) & (de.log2FC_apeglm >= 1)].stat.abs().nlargest(20)
    assert set(up.gene_id) == set(kept.index)          # the largest |Wald statistic| are kept


def test_log_cpm_removes_depth_and_keeps_fold_changes():
    from sgr import lesion_signature as ls
    rng = np.random.default_rng(7)
    counts = pd.DataFrame(rng.poisson(200, (3000, 6)).astype(float), index=[f"g{i}" for i in range(3000)],
                          columns=list("abcdef"))
    counts.iloc[:, 3:] *= 3                              # three-fold deeper libraries
    counts.iloc[:40, [1, 4]] *= 4                        # 40 genes four-fold up in b and e
    e = ls.log_cpm(counts)
    assert e.median().max() - e.median().min() < 0.02
    assert (e.iloc[:40, 1] - e.iloc[:40, 0]).mean() == pytest.approx(2, abs=0.05)
    score = ls.module_score(e, list(e.index[:40]), list(e.index[40:80]))
    assert score[["b", "e"]].min() > score[["a", "c", "d", "f"]].max()


def test_signature_verdicts():
    from sgr import lesion_signature as ls
    fg = pd.DataFrame({"contrast": ["A", "A", "B", "B", "C", "C", "D", "D"], "set": ["up", "down"] * 4,
                       "NES": [2.0, -2.0, -2.0, 2.0, 2.0, -0.5, 2.0, np.nan],
                       "pval": [0.001] * 8, "padj_all": [0.001, 0.001, 0.001, 0.001, 0.001, 0.6, 0.001, np.nan],
                       "size": [50] * 8})
    out = ls.verdicts(fg, pd.DataFrame({"contrast": list("ABCD")}), 0.05).set_index("contrast").outcome
    assert out.to_dict() == {"A": "replicates", "B": "reverses", "C": "neither", "D": "not estimable"}


# ---------------------------------------------------------------------------- variance ladder

def test_variance_components_are_recovered():
    from sgr import variance_ladder as vl
    rng = np.random.default_rng(8)
    genes = 6000
    # unbalanced sites with a fixed covariate
    site = np.repeat(["A", "B", "C"], [20, 10, 14])
    frame = pd.DataFrame({"site": site, "pgd": rng.choice(["PGD1", "PGD3"], 44)})
    y = (rng.normal(0, np.sqrt(0.3), (genes, 3))[:, pd.factorize(site)[0]]
         + rng.normal(0, np.sqrt(0.1), (genes, 44)) + 0.5 * (frame.pgd == "PGD3").to_numpy())
    ms = vl.nested_mean_squares(y, frame, ["pgd"], "site")
    assert (ms["df_unit"], ms["df_res"]) == (2, 40)
    assert vl.component(ms["ms_unit"], ms["ms_res"], ms["n0"]).mean() == pytest.approx(0.3, abs=0.02)
    assert ms["ms_res"].mean() == pytest.approx(0.1, abs=0.005)
    # tanks nested in origin: the design with the groups is rank deficient
    origin = np.repeat(["RAS", "LOCH"], 12)
    tank = np.tile(np.repeat(["T14", "T15", "T16"], 4), 2)
    fr = pd.DataFrame({"group": [o + s for o, s in zip(origin, np.tile(["c", "c", "p", "p"], 6))],
                       "unit": [o + t for o, t in zip(origin, tank)]})
    y = (rng.normal(0, np.sqrt(0.05), (genes, 6))[:, pd.factorize(fr.unit)[0]]
         + rng.normal(0, np.sqrt(0.2), (genes, 24)) + (origin == "LOCH"))
    ms = vl.nested_mean_squares(y, fr, ["group"], "unit")
    assert (ms["df_unit"], ms["df_res"], ms["n0"]) == (4, 16, pytest.approx(4))
    assert vl.component(ms["ms_unit"], ms["ms_res"], ms["n0"]).mean() == pytest.approx(0.05, abs=0.006)
    assert ms["ms_res"].mean() == pytest.approx(0.2, abs=0.006)


def test_mean_square_moderation_recovers_the_prior():
    from sgr import variance_ladder as vl
    rng = np.random.default_rng(9)
    true = 0.4 * 6 / rng.chisquare(6, 40000)
    observed = true * rng.chisquare(2, 40000) / 2
    s0, d0 = vl.fit_f_dist(observed, 2)
    assert s0 == pytest.approx(0.4, rel=0.1) and d0 == pytest.approx(6, rel=0.2)
    post, _, _ = vl.squeeze(observed, 2)
    assert np.abs(post - true).mean() < 0.7 * np.abs(observed - true).mean()


def test_power_and_false_positive_formulas():
    from scipy import stats
    from sgr import variance_ladder as vl
    assert vl.power_site_means(0.0, 0.04, 0.3, 5, 6) == pytest.approx(0.001, abs=1e-4)
    power = [vl.power_site_means(1.0, 0.04, 0.3, s, 6) for s in range(2, 13)]
    assert all(b > a for a, b in zip(power, power[1:]))            # more sites, more power
    df, se = 10, np.sqrt(2 * (0.04 + 0.3 / 6) / 6)
    crit = stats.t.ppf(1 - 0.0005, df)
    assert power[4] == pytest.approx(stats.nct.sf(crit, df, 1 / se), abs=2e-3)
    assert vl.power_site_means(2.0, 0.0, 0.001, 12, 12) == pytest.approx(1.0)   # no NaN at huge effects
    rng = np.random.default_rng(10)
    sim = vl.simulate(0.0, 0.04, 0.3, 4, 12, 0.001, 200000, rng)
    assert sim["site_mean_test"] == pytest.approx(0.001, abs=4e-4)
    assert sim["naive_test"] == pytest.approx(vl.naive_false_positive_rate(0.04, 0.3, 4, 12), rel=0.15)
    assert sim["naive_test"] > 10 * 0.001                            # fish are not replicates


def test_tank_counts_are_summed_within_origin():
    from sgr import tank_unit
    sheet = pd.DataFrame({"sample_id": list("abcdefgh"), "stim": ["control"] * 4 + ["polyIC"] * 4,
                          "rearing": ["RAS", "RAS", "LOCH", "LOCH"] * 2, "tank": ["T14"] * 8})
    counts = pd.DataFrame([[1, 2, 3, 4, 5, 6, 7, 8]], index=["g"], columns=list("abcdefgh"))
    summed, col = tank_unit.tank_counts(counts, sheet, "control")
    assert summed.loc["g"].to_dict() == {"LOCH_T14": 7, "RAS_T14": 3}   # tank 14 of each origin apart
    assert col.set_index("sample").rearing.to_dict() == {"LOCH_T14": "LOCH", "RAS_T14": "RAS"}
