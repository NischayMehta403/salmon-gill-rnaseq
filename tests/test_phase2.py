"""Unit tests for the phase-2 modules: genotypes, ohnologues, record checks."""
import gzip
import hashlib

import numpy as np
import pandas as pd
import pytest

from sgr import external_checks, genotype, ohnologues, records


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
