"""Genetic provenance and sample identity from RNA-seq reads (DECISIONS.md D-023).

Reads are aligned to one transcript per gene plus the mitochondrial genome
(workflow/scripts/genotype_run.sh). This module builds that reference, lists the runs, and
turns allele counts at candidate sites into genotypes, a lineage PCA, an ancestry index,
KING-robust kinship and mitochondrial haplotypes. Every threshold is the one fixed in D-023;
the sensitivity analyses added afterwards are marked as such.

Genotype codes: 0 homozygous reference, 1 heterozygous, 2 homozygous alternative, -1 missing.
"""
from __future__ import annotations

import argparse
import json
import logging
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

log = logging.getLogger(__name__)
MITO = "NC_001960.1"

# ---------------------------------------------------------------------------- reference


def longest_per_gene(t2g: pd.DataFrame) -> pd.DataFrame:
    """One transcript per gene: the longest, ties broken by accession."""
    return (t2g.sort_values(["gene_id", "length", "transcript_id"], ascending=[True, False, True])
            .drop_duplicates("gene_id").reset_index(drop=True))


def target_genes(median_tpm: pd.DataFrame, molecule: pd.Series, min_tpm: float = 10) -> list[str]:
    """Protein-coding genes whose median TPM is at least ``min_tpm`` in every dataset."""
    ok = median_tpm.index[(median_tpm.fillna(0) >= min_tpm).all(axis=1)]
    return sorted(g for g in ok if molecule.get(g) == "mRNA")


def build_reference(tx2gene: Path, fasta: Path, mito: Path, tpm_tables: dict[str, Path] | None,
                    out_dir: Path, min_tpm: float = 10, target_sites: Path | None = None) -> dict:
    """One transcript per gene plus the mitochondrial genome, and the target regions. The
    targets are the genes with median TPM >= ``min_tpm`` in every dataset (D-023) or, with
    ``target_sites``, the transcripts that carry the committed candidate sites (D-029)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    t2g = pd.read_csv(tx2gene, sep="\t")
    one = longest_per_gene(t2g)
    keep = set(one.transcript_id)
    with open(fasta) as fh, open(out_dir / "one_per_gene.fa", "w") as out:
        write = False
        for line in fh:
            if line.startswith(">"):
                acc = line[1:].split()[0]
                write = acc in keep
                if write:
                    out.write(f">{acc}\n")
            elif write:
                out.write(line)
        for line in open(mito):
            out.write(f">{MITO}\n" if line.startswith(">") else line)
    mito_len = sum(len(line.strip()) for line in open(mito) if not line.startswith(">"))
    one[["transcript_id", "gene_id", "length", "molecule"]].to_csv(
        out_dir / "one_per_gene.tsv", sep="\t", index=False)
    if target_sites is not None:
        carriers = set(pd.read_csv(target_sites, sep="\t", header=None, usecols=[0])[0])
        tg = one[one.transcript_id.isin(carriers)]
    else:
        med = pd.DataFrame({d: pd.read_csv(p, sep="\t", index_col=0).median(axis=1)
                            for d, p in tpm_tables.items()})
        genes = target_genes(med, one.set_index("gene_id").molecule, min_tpm)
        tg = one[one.gene_id.isin(genes)]
    tg[["transcript_id", "gene_id", "length"]].to_csv(out_dir / "target_genes.tsv", sep="\t", index=False)
    with open(out_dir / "targets.bed", "w") as bed, open(out_dir / "regions.bed", "w") as reg:
        for r in tg.itertuples():
            bed.write(f"{r.transcript_id}\t0\t{r.length}\n")
            reg.write(f"{r.transcript_id}\t0\t{r.length}\n")
        reg.write(f"{MITO}\t0\t{mito_len}\n")
    info = {"genes": int(len(one)), "target_genes": int(len(tg)),
            "target_bases": int(tg.length.sum()),
            "targets_from": str(target_sites) if target_sites is not None else f"median TPM >= {min_tpm}",
            "datasets_for_targets": sorted(tpm_tables or {}), "mitochondrion": MITO,
            "mitochondrion_length": mito_len}
    (out_dir / "reference.json").write_text(json.dumps(info, indent=1))
    return info


def run_list(sheets: dict[str, Path], target_bases: float, panel_size: int,
             other_bases: float | None = None) -> pd.DataFrame:
    """Runs of every dataset, with the number of spots that gives about ``target_bases`` of
    sequence (``other_bases`` for runs outside the discovery panel, if given), and a flag for
    the discovery panel (the first ``panel_size`` rows of a sheet)."""
    rows = []
    for ds, path in sheets.items():
        s = pd.read_csv(path, sep="\t")
        # A run without a recorded spot length takes the median of its dataset.
        s["read_length"] = s.read_length.fillna(s.read_length.median())
        for i, r in enumerate(s.itertuples()):
            bases = target_bases if i < panel_size or other_bases is None else other_bases
            want = math.ceil(bases / float(r.read_length) / 1e5) * 100000
            # A run without a recorded spot count is not capped; fastq-dump stops at its end.
            spots = want if pd.isna(r.spots) else min(want, int(r.spots))
            rows.append({"dataset": ds, "sample_id": r.sample_id, "run": r.run, "layout": r.layout,
                         "read_length": float(r.read_length), "spots": int(spots),
                         "panel": int(i < panel_size)})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------- genotypes


def read_site_counts(path: Path, sites: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    """Reference and alternative read depths of one run at the candidate sites.

    ``path`` holds bcftools-query lines ``CHROM POS REF ALT AD``; AD lists the depth of REF and
    of each allele in ALT, in order. Sites without a line have depth 0."""
    ref = np.zeros(len(sites), dtype=np.int32)
    alt = np.zeros(len(sites), dtype=np.int32)
    index = {(c, p): i for i, (c, p) in enumerate(zip(sites.chrom, sites.pos))}
    alt_allele = sites.alt.to_numpy()
    with open(path) as fh:
        for line in fh:
            chrom, pos, _, alts, ad = line.rstrip("\n").split("\t")
            i = index.get((chrom, int(pos)))
            if i is None or ad == ".":
                continue
            depths = [int(x) if x != "." else 0 for x in ad.split(",")]
            ref[i] = depths[0]
            alleles = alts.split(",")
            if alt_allele[i] in alleles:
                alt[i] = depths[1 + alleles.index(alt_allele[i])]
    return ref, alt


def call_genotypes(ref: np.ndarray, alt: np.ndarray, min_depth: int = 8, hom_ref_max: float = 0.10,
                   het: tuple[float, float] = (0.25, 0.75), hom_alt_min: float = 0.90) -> np.ndarray:
    depth = ref + alt
    with np.errstate(divide="ignore", invalid="ignore"):
        frac = np.where(depth > 0, alt / np.maximum(depth, 1), np.nan)
    g = np.full(ref.shape, -1, dtype=np.int8)
    ok = depth >= min_depth
    g[ok & (frac <= hom_ref_max)] = 0
    g[ok & (frac >= het[0]) & (frac <= het[1])] = 1
    g[ok & (frac >= hom_alt_min)] = 2
    return g


def site_filter(g: np.ndarray, dataset: np.ndarray, min_call: float = 0.8, min_call_dataset: float = 0.5,
                max_het: float = 0.7) -> pd.DataFrame:
    """Per-site statistics and the pass flag. ``g`` is runs x sites."""
    called = g >= 0
    n = called.sum(0)
    call_rate = n / g.shape[0]
    het = (g == 1).sum(0) / np.maximum(n, 1)
    alt_freq = np.where(n > 0, (g * called).sum(0) / np.maximum(2 * n, 1), np.nan)
    per_ds = np.array([called[dataset == d].mean(0) for d in pd.unique(dataset)])
    out = pd.DataFrame({"call_rate": call_rate, "min_dataset_call_rate": per_ds.min(0),
                        "het_fraction": het, "alt_freq": alt_freq})
    out["polymorphic"] = (out.alt_freq > 0) & (out.alt_freq < 1)
    out["pass"] = ((out.call_rate >= min_call) & (out.min_dataset_call_rate >= min_call_dataset)
                   & (out.het_fraction <= max_het) & out.polymorphic)
    return out


def king_robust(g: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """KING-robust kinship for every pair of rows of ``g`` (Manichaikul et al. 2010):
    (N_het,het - 2 N_opposite-homozygotes) / (N_het(i) + N_het(j)), over sites called in both.
    Returns (kinship, number of shared sites). Identical genotypes give 0.5."""
    het = (g == 1).astype(np.float32)
    hom0 = (g == 0).astype(np.float32)
    hom2 = (g == 2).astype(np.float32)
    called = (g >= 0).astype(np.float32)
    hethet = het @ het.T
    opposite = hom0 @ hom2.T + hom2 @ hom0.T
    het_i = het @ called.T          # hets of i at sites where j is called
    denom = het_i + het_i.T
    with np.errstate(divide="ignore", invalid="ignore"):
        k = np.where(denom > 0, (hethet - 2 * opposite) / denom, np.nan)
    return k, called @ called.T


def discordance(g: np.ndarray) -> np.ndarray:
    """Share of sites called in both runs at which the two genotypes differ."""
    called = (g >= 0).astype(np.float32)
    same = sum((g == v).astype(np.float32) @ (g == v).astype(np.float32).T for v in (0, 1, 2))
    shared = called @ called.T
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(shared > 0, 1 - same / shared, np.nan)


def pca(g: np.ndarray, fit: np.ndarray, n_components: int = 6) -> tuple[np.ndarray, np.ndarray]:
    """PCA of standardised genotypes, fitted on rows ``fit`` and applied to all rows.
    Missing genotypes take the fit-set mean, so they do not move a run. Sites that are
    monomorphic in the fit set are dropped. Returns (scores, explained-variance ratio)."""
    x = g.astype(np.float64)
    x[g < 0] = np.nan
    mean = np.nanmean(x[fit], axis=0)
    p = mean / 2
    keep = (p > 0) & (p < 1) & np.isfinite(p)
    x, mean, p = x[:, keep], mean[keep], p[keep]
    z = (x - mean) / np.sqrt(2 * p * (1 - p))
    z[np.isnan(z)] = 0.0
    _, s, vt = np.linalg.svd(z[fit], full_matrices=False)
    k = min(n_components, len(s))
    return z @ vt[:k].T, (s ** 2 / np.sum(s ** 2))[:k]


def alt_frequency(g: np.ndarray) -> np.ndarray:
    called = g >= 0
    n = called.sum(0)
    return np.where(n > 0, (g * called).sum(0) / np.maximum(2 * n, 1), np.nan)


def ancestry_index(g: np.ndarray, north_american: list[np.ndarray], european: np.ndarray,
                   min_diff: float = 0.8) -> tuple[np.ndarray, np.ndarray]:
    """Share of North American-type alleles at diagnostic sites, per run.

    A site is diagnostic if the alternative-allele frequency of each North American anchor
    differs from that of the European anchor by at least ``min_diff``, in the same direction.
    Returns (index per run, boolean mask of diagnostic sites)."""
    f_eu = alt_frequency(g[european])
    diffs = np.array([alt_frequency(g[rows]) - f_eu for rows in north_american])
    up = (diffs >= min_diff).all(0)
    down = (diffs <= -min_diff).all(0)
    diag = up | down
    x = g[:, diag].astype(np.float64)
    x[x < 0] = np.nan
    na_dose = np.where(up[diag], x, 2 - x)       # copies of the North American-type allele
    with np.errstate(invalid="ignore"):
        idx = np.nanmean(na_dose, axis=1) / 2
    return idx, diag


# ---------------------------------------------------------------------------- mitochondria


def mito_consensus(path: Path, length: int, min_depth: int = 20, min_major: float = 0.9) -> np.ndarray:
    """Consensus base at each mitochondrial position ('N' where depth or agreement is low)."""
    cons = np.full(length, "N", dtype="U1")
    with open(path) as fh:
        for line in fh:
            pos, ref, alts, ad = line.rstrip("\n").split("\t")
            if ad == "." or len(ref) != 1:
                continue
            alleles = [ref] + [a for a in alts.split(",")]
            depths = [int(x) if x != "." else 0 for x in ad.split(",")]
            pairs = [(d, a) for a, d in zip(alleles, depths) if a in "ACGT" and len(a) == 1]
            total = sum(d for d, _ in pairs)
            if not pairs or total < min_depth:
                continue
            d, a = max(pairs)
            if d / total >= min_major:
                cons[int(pos) - 1] = a
    return cons


def mito_distance(cons: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Pairwise number of differing bases and of positions called in both. ``cons`` is
    runs x positions."""
    called = (cons != "N")
    shared = called.astype(np.float32) @ called.astype(np.float32).T
    same = sum((cons == b).astype(np.float32) @ (cons == b).astype(np.float32).T for b in "ACGT")
    return shared - same, shared


def core_positions(cons: np.ndarray, min_runs: float = 0.9) -> np.ndarray:
    """Positions with a consensus base in at least ``min_runs`` of the runs. Libraries differ
    in which parts of the mitochondrial genome they cover, so runs are compared on these."""
    return (cons != "N").mean(0) >= min_runs if len(cons) else np.zeros(cons.shape[1], dtype=bool)


def mito_clades(cons: np.ndarray, min_called: int = 100,
                min_core_called: float = 0.8) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Two top-level clades (average linkage on differences per kb of core sequence) and
    haplotype numbers (runs with no difference on the core share a haplotype).

    Runs with a consensus at fewer than ``min_called`` positions are set aside before the
    core is defined, so a failed run cannot empty it. Runs with a consensus at fewer than
    ``min_core_called`` of the core positions get -1. Returns (clade, haplotype, core mask)."""
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform
    usable = (cons != "N").sum(1) >= min_called
    core = core_positions(cons[usable])
    c = cons[:, core]
    ok = usable & ((c != "N").mean(1) >= min_core_called if core.any() else False)
    clade = np.full(len(cons), -1)
    hap = np.full(len(cons), -1)
    if ok.sum() < 2:
        return clade, hap, core
    diff, shared = mito_distance(c[ok])
    d = diff / np.maximum(shared, 1) * 1000
    np.fill_diagonal(d, 0)
    clade[ok] = fcluster(linkage(squareform(d, checks=False), method="average"), t=2, criterion="maxclust")
    hap[ok] = fcluster(linkage(squareform(diff, checks=False), method="single"), t=0.5, criterion="distance")
    return clade, hap, core


# ---------------------------------------------------------------------------- analysis

ANCHORS = {"north_american": ["PRJNA816922", "PRJNA1116796"], "european": ["E-MTAB-8276"]}
PREDICTED = {"GSE166760": "north_american", "GSE179972": "european", "E-MTAB-8855": "european",
             "PRJNA852873": "european", "PRJNA552604": "european", "PRJNA1244153": "none"}
SAME, FIRST_DEGREE = 0.354, 0.177


def expected_same_fish(runs: pd.DataFrame, sheets: dict[str, pd.DataFrame]) -> set[frozenset]:
    """Pairs of runs that the sample sheets label as the same fish (D-023, H-G3)."""
    pairs = set()
    for ds in ("PRJNA1116796", "GSE166760"):
        s = sheets[ds]
        for _, grp in s.groupby("fish"):
            r = list(grp.run)
            pairs |= {frozenset((a, b)) for i, a in enumerate(r) for b in r[i + 1:]}
    return pairs


def one_fish_per_run(runs: pd.DataFrame, sheets: dict[str, pd.DataFrame],
                     per_dataset: int | None = 8) -> np.ndarray:
    """One run per labelled fish, and at most ``per_dataset`` runs per dataset (None: no
    limit). The PCA is fitted on these rows; anchor allele frequencies use the unlimited set."""
    fit = np.zeros(len(runs), dtype=bool)
    for ds, grp in runs.groupby("dataset", sort=False):
        s = sheets[ds]
        fish = s.set_index("run")["fish"] if "fish" in s.columns else pd.Series(dtype=object)
        seen, n = set(), 0
        for i, run in zip(grp.index, grp.run):
            f = fish.get(run, run) if ds in ("PRJNA1116796", "GSE166760") else run
            if f in seen or (per_dataset is not None and n >= per_dataset):
                continue
            seen.add(f)
            fit[i] = True
            n += 1
    return fit


def separating_component(scores: np.ndarray, dataset: np.ndarray, max_pc: int = 3) -> int | None:
    """First component on which the two anchor groups do not overlap (H-G1)."""
    na = np.isin(dataset, ANCHORS["north_american"])
    eu = np.isin(dataset, ANCHORS["european"])
    for k in range(min(max_pc, scores.shape[1])):
        a, b = scores[na, k], scores[eu, k]
        if a.min() > b.max() or a.max() < b.min():
            return k
    return None


def relation(kinship: np.ndarray, shared: np.ndarray, min_sites: int = 200) -> np.ndarray:
    """Relationship class of a pair from its kinship and number of shared sites (H-G3)."""
    return np.select([np.asarray(shared) < min_sites, np.asarray(kinship) >= SAME,
                      np.asarray(kinship) >= FIRST_DEGREE],
                     ["too few sites", "same individual", "first-degree"], "other")


def pair_frame(g: np.ndarray, runs: pd.DataFrame, rows: np.ndarray, expected: set[frozenset],
               min_sites: int = 200) -> pd.DataFrame:
    """Kinship, discordance and shared sites of every pair among ``rows`` of ``g``."""
    sub = g[rows]
    kin, n_shared = king_robust(sub)
    disc = discordance(sub)
    i, j = np.triu_indices(len(rows), 1)
    ds, run, sid = (runs[c].to_numpy()[rows] for c in ("dataset", "run", "sample_id"))
    pair = pd.DataFrame({"dataset_a": ds[i], "dataset_b": ds[j], "run_a": run[i], "run_b": run[j],
                         "sample_a": sid[i], "sample_b": sid[j], "kinship": kin[i, j],
                         "discordance": disc[i, j], "shared_sites": n_shared[i, j].astype(int)})
    pair["labelled_same_fish"] = [frozenset((a, b)) in expected for a, b in zip(pair.run_a, pair.run_b)]
    pair["enough_sites"] = pair.shared_sites >= min_sites
    pair["relation"] = relation(pair.kinship, pair.shared_sites, min_sites)
    return pair


def identity_summary(within: pd.DataFrame) -> pd.DataFrame:
    """One row per dataset: labelled same-fish pairs found, unexpected hits, kinship."""
    tests = []
    for ds, grp in within.groupby("dataset_a", sort=False):
        lab, same = grp.labelled_same_fish, grp.relation == "same individual"
        tests.append({"dataset": ds, "pairs": len(grp), "pairs_too_few_sites": int((~grp.enough_sites).sum()),
                      "labelled_same_fish": int(lab.sum()),
                      "labelled_same_and_called_same": int((lab & same).sum()),
                      "labelled_different_but_called_same": int((~lab & same).sum()),
                      "first_degree_pairs": int((grp.relation == "first-degree").sum()),
                      "kinship_median": grp.kinship.median(),
                      "kinship_same_fish_min": grp.kinship[lab].min() if lab.any() else np.nan,
                      "kinship_other_max": grp.kinship[~lab].max()})
    return pd.DataFrame(tests)


def lineage_table(per_run: pd.DataFrame, index: str, pc: str | None) -> pd.DataFrame:
    """Ancestry-index summary and call per dataset (H-G2)."""
    rows = []
    for ds, grp in per_run.groupby("dataset", sort=False):
        role = ("anchor: North American" if ds in ANCHORS["north_american"] else
                "anchor: European" if ds in ANCHORS["european"] else "predicted: " + PREDICTED.get(ds, "none"))
        a = grp[index]
        call = ("anchor" if role.startswith("anchor") else
                "North American-like" if a.median() > 0.75 else
                "European-like" if a.median() < 0.25 else "intermediate")
        rows.append({"dataset": ds, "role": role, "runs": len(grp),
                     "ancestry_index_median": a.median(), "ancestry_index_min": a.min(),
                     "ancestry_index_max": a.max(), "call": call,
                     "lineage_pc_median": np.nan if pc is None else grp[pc].median(),
                     "lineage_pc_min": np.nan if pc is None else grp[pc].min(),
                     "lineage_pc_max": np.nan if pc is None else grp[pc].max()})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------- sensitivity analyses
# Added after the pre-registered site filter left 246 of 52,193 candidate sites (D-023,
# deviations). That filter asks for a call rate of 0.5 in every dataset at once, so the
# dataset with the least gene coverage sets the sites for all of them, and 200 shared sites
# is then out of reach for some pairs. Here each question uses the sites informative for it:
# sites called in half the runs of the dataset (identity within a dataset), of both datasets
# (identity across datasets) or of all runs (lineage). The paralogue filter, the genotype
# rules and the relationship thresholds are those of D-023.

SENSITIVITY_MIN_CALL = 0.5


def identity_within_datasets(g: np.ndarray, runs: pd.DataFrame, expected: set[frozenset],
                             keep: np.ndarray, min_call: float = SENSITIVITY_MIN_CALL,
                             min_sites: int = 200) -> tuple[pd.DataFrame, dict[str, int]]:
    """Within-dataset pairs, each dataset on its own sites: ``keep`` and called in at least
    ``min_call`` of the dataset's runs. Returns (pairs, sites per dataset)."""
    dataset = runs.dataset.to_numpy()
    frames, n_sites = [], {}
    for d in pd.unique(dataset):
        rows = np.where(dataset == d)[0]
        cols = keep & ((g[rows] >= 0).mean(0) >= min_call)
        n_sites[d] = int(cols.sum())
        frames.append(pair_frame(g[:, cols], runs, rows, expected, min_sites))
    return pd.concat(frames, ignore_index=True), n_sites


def identity_across_datasets(g: np.ndarray, runs: pd.DataFrame, keep: np.ndarray,
                             min_call: float = SENSITIVITY_MIN_CALL, min_sites: int = 200) -> pd.DataFrame:
    """Every run of one dataset against every run of another, on sites called in at least
    ``min_call`` of the runs of both. One row per pair of datasets."""
    dataset = runs.dataset.to_numpy()
    names = list(pd.unique(dataset))
    rows = []
    for x, a in enumerate(names):
        for b in names[x + 1:]:
            ra, rb = np.where(dataset == a)[0], np.where(dataset == b)[0]
            cols = keep & ((g[ra] >= 0).mean(0) >= min_call) & ((g[rb] >= 0).mean(0) >= min_call)
            kin, n_shared = king_robust(g[np.ix_(np.r_[ra, rb], np.where(cols)[0])])
            k, n = kin[:len(ra), len(ra):], n_shared[:len(ra), len(ra):]
            ok = n >= min_sites
            kv = k[ok]
            rows.append({"dataset_a": a, "dataset_b": b, "sites": int(cols.sum()), "pairs": int(k.size),
                         "pairs_enough_sites": int(ok.sum()),
                         "kinship_median": float(np.median(kv)) if kv.size else np.nan,
                         "kinship_max": float(kv.max()) if kv.size else np.nan,
                         "first_degree_pairs": int(((kv >= FIRST_DEGREE) & (kv < SAME)).sum()),
                         "same_individual_pairs": int((kv >= SAME).sum())})
    return pd.DataFrame(rows)


def ambiguous_share(ref: np.ndarray, alt: np.ndarray, keep: np.ndarray, min_depth: int = 8) -> np.ndarray:
    """Per run, the share of sites with enough depth whose alternative fraction falls between
    the genotype bands (0.10-0.25 or 0.75-0.90), so that no genotype is called. A library that
    mixes two fish has more such sites."""
    r, a = ref[:, keep].astype(np.float64), alt[:, keep].astype(np.float64)
    depth = r + a
    ok = depth >= min_depth
    with np.errstate(divide="ignore", invalid="ignore"):
        f = np.where(ok, a / np.maximum(depth, 1), np.nan)
    gap = ok & (((f > 0.10) & (f < 0.25)) | ((f > 0.75) & (f < 0.90)))
    return gap.sum(1) / np.maximum(ok.sum(1), 1)


def expression_similarity(pairs: pd.DataFrame, tpm_dir: Path, min_tpm: float = 1.0) -> pd.DataFrame:
    """Pearson correlation of log2(TPM + 1) between the two runs of each pair, over genes with
    TPM > ``min_tpm`` in at least half of the dataset's samples, and its rank among all pairs
    of samples in the dataset's primary analysis (1 = the most similar). Samples left out of
    that analysis get no value."""
    out = pairs[["dataset_a", "sample_a", "sample_b"]].copy()
    out["expression_r"], out["expression_rank"], out["expression_pairs"] = np.nan, np.nan, np.nan
    for ds, grp in pairs.groupby("dataset_a"):
        path = Path(tpm_dir, ds, "gene_tpm.tsv.gz")
        if not path.exists():
            continue
        tpm = pd.read_csv(path, sep="\t", index_col=0).select_dtypes("number")
        expr = np.log2(tpm[(tpm > min_tpm).mean(axis=1) >= 0.5] + 1)
        c = expr.corr()
        upper = c.where(np.triu(np.ones(c.shape, dtype=bool), 1)).stack().dropna()
        for idx, a, b in zip(grp.index, grp.sample_a, grp.sample_b):
            if a in c.index and b in c.index:
                r = c.loc[a, b]
                out.loc[idx, ["expression_r", "expression_rank", "expression_pairs"]] = (
                    r, int((upper > r).sum()) + 1, len(upper))
    return out[["expression_r", "expression_rank", "expression_pairs"]]


def genetic_individuals(runs: pd.DataFrame, pairs: pd.DataFrame, min_kinship: float) -> np.ndarray:
    """One run per genetic individual: runs joined by a pair with kinship >= ``min_kinship``
    form one individual, and its first run in ``runs`` is kept."""
    parent = {r: r for r in runs.run}

    def find(r):
        while parent[r] != r:
            parent[r] = parent[parent[r]]
            r = parent[r]
        return r

    for a, b in zip(pairs.run_a[pairs.kinship >= min_kinship], pairs.run_b[pairs.kinship >= min_kinship]):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[max(ra, rb, key=list(parent).index)] = min(ra, rb, key=list(parent).index)
    roots = [find(r) for r in runs.run]
    return np.array([r == root for r, root in zip(runs.run, roots)])


def hudson_fst(g: np.ndarray, rows_a: np.ndarray, rows_b: np.ndarray) -> float:
    """Hudson's Fst between two groups of runs, as a ratio of averages over sites (Bhatia et
    al. 2013). Sites with fewer than two called alleles in either group are skipped."""
    out = []
    for rows in (rows_a, rows_b):
        x = g[rows]
        n = 2 * (x >= 0).sum(0)
        out.append((np.where(x >= 0, x, 0).sum(0) / np.maximum(n, 1), n))
    (pa, na), (pb, nb) = out
    ok = (na >= 2) & (nb >= 2)
    pa, pb, na, nb = pa[ok], pb[ok], na[ok], nb[ok]
    num = (pa - pb) ** 2 - pa * (1 - pa) / (na - 1) - pb * (1 - pb) / (nb - 1)
    den = pa * (1 - pb) + pb * (1 - pa)
    return float(num.sum() / den.sum()) if den.sum() > 0 else np.nan


def fst_table(g: np.ndarray, runs: pd.DataFrame, keep: np.ndarray, individual: np.ndarray,
              min_call: float = SENSITIVITY_MIN_CALL) -> pd.DataFrame:
    """Hudson's Fst for every pair of datasets, one run per genetic individual, on sites in
    ``keep`` called in at least ``min_call`` of those runs in both datasets (exploratory)."""
    dataset = runs.dataset.to_numpy()
    names = list(pd.unique(dataset))
    rows = []
    for x, a in enumerate(names):
        for b in names[x + 1:]:
            ra = np.where((dataset == a) & individual)[0]
            rb = np.where((dataset == b) & individual)[0]
            cols = keep & ((g[ra] >= 0).mean(0) >= min_call) & ((g[rb] >= 0).mean(0) >= min_call)
            sub = g[:, cols]
            rows.append({"dataset_a": a, "dataset_b": b, "individuals_a": len(ra), "individuals_b": len(rb),
                         "sites": int(cols.sum()), "fst": hudson_fst(sub, ra, rb)})
    return pd.DataFrame(rows)


def lineage_of(lineage: pd.DataFrame) -> dict[str, str]:
    """Lineage per dataset: the stock named in the record for an anchor, else the genotype call."""
    out = {}
    for r in lineage.itertuples():
        if r.role.startswith("anchor"):
            out[r.dataset] = r.role.split(": ", 1)[1]
        else:
            out[r.dataset] = {"North American-like": "North American", "European-like": "European"}.get(r.call, r.call)
    return out


def theme_pair_lineage(synthesis: dict, lineage: pd.DataFrame, fst: pd.DataFrame) -> pd.DataFrame:
    """Each D-011 theme pair annotated as same-lineage or cross-lineage (D-023, use of the
    result), with the Fst between its two datasets."""
    lin = lineage_of(lineage)
    label = {d["id"]: d["label"] for d in synthesis["datasets"]}
    f = {frozenset((r.dataset_a, r.dataset_b)): r.fst for r in fst.itertuples()}
    rows = []
    for t in synthesis["theme_pairs"]:
        a, b = (x.split(":")[0] for x in (t["a"], t["b"]))
        rows.append({"theme": t["theme"], "dataset_a": a, "label_a": label.get(a, a), "lineage_a": lin.get(a),
                     "dataset_b": b, "label_b": label.get(b, b), "lineage_b": lin.get(b),
                     "pair": "same lineage" if lin.get(a) == lin.get(b) else "cross-lineage",
                     "fst": f.get(frozenset((a, b)), np.nan)})
    return pd.DataFrame(rows)


def analyse(run_table: Path, sites_file: Path, counts_dir: Path, sheet_dir: Path, ref_json: Path,
            out_dir: Path, tpm_dir: Path | None = None, synthesis: Path | None = None) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    runs = pd.read_csv(run_table, sep="\t")
    runs = runs[[Path(counts_dir, f"{r}.sites.tsv").exists() for r in runs.run]].reset_index(drop=True)
    sheets = {d: pd.read_csv(sheet_dir / f"{d}.tsv", sep="\t") for d in runs.dataset.unique()}
    sites = pd.read_csv(sites_file, sep="\t", header=None, names=["chrom", "pos", "ref", "alt"])
    dataset = runs.dataset.to_numpy()

    ref = np.zeros((len(runs), len(sites)), dtype=np.int32)
    alt = np.zeros_like(ref)
    for i, run in enumerate(runs.run):
        ref[i], alt[i] = read_site_counts(Path(counts_dir, f"{run}.sites.tsv"), sites)
    g = call_genotypes(ref, alt)
    sf = site_filter(g, dataset)
    pd.concat([sites, sf], axis=1).to_csv(out_dir / "sites.tsv.gz", sep="\t", index=False)
    gp = g[:, sf["pass"].to_numpy()]
    summary = {"runs": int(len(runs)), "candidate_sites": int(len(sites)),
               "sites_passing_filters": int(gp.shape[1]),
               "sites_removed_for_heterozygosity": int((sf.het_fraction > 0.7).sum())}

    # per-run statistics
    called = gp >= 0
    not_paralogue = (sf.het_fraction <= 0.7).to_numpy()
    per_run = runs[["dataset", "sample_id", "run", "spots", "panel"]].copy()
    per_run["sites_called"] = called.sum(1)
    per_run["het_rate"] = (gp == 1).sum(1) / np.maximum(called.sum(1), 1)
    per_run["hom_alt_rate"] = (gp == 2).sum(1) / np.maximum(called.sum(1), 1)
    per_run["ambiguous_share"] = ambiguous_share(ref, alt, not_paralogue)

    # H-G1: lineage PCA
    fit = one_fish_per_run(runs, sheets)
    scores, evr = pca(gp, fit)
    for k in range(scores.shape[1]):
        per_run[f"PC{k + 1}"] = scores[:, k]
    per_run["pca_fit"] = fit.astype(int)
    sep = separating_component(scores, dataset)
    summary["pca_explained_variance"] = [round(float(v), 4) for v in evr]
    summary["lineage_component"] = None if sep is None else f"PC{sep + 1}"

    # ancestry index from the anchors
    unique = one_fish_per_run(runs, sheets, per_dataset=None)
    na_rows = [np.where((dataset == d) & unique)[0] for d in ANCHORS["north_american"]]
    eu_rows = np.where(np.isin(dataset, ANCHORS["european"]) & unique)[0]
    idx, diag = ancestry_index(gp, na_rows, eu_rows)
    per_run["ancestry_index"] = idx
    per_run["diagnostic_sites_called"] = (gp[:, diag] >= 0).sum(1)
    summary["diagnostic_sites"] = int(diag.sum())

    # mitochondria
    mito_len = json.loads(Path(ref_json).read_text())["mitochondrion_length"]
    cons = np.array([mito_consensus(Path(counts_dir, f"{r}.mito.tsv"), mito_len) for r in runs.run])
    clade, hap, core = mito_clades(cons)
    diff, shared = mito_distance(cons[:, core])
    per_run["mito_sites_called"] = (cons != "N").sum(1)
    per_run["mito_clade"] = clade
    per_run["mito_haplotype"] = hap
    variable = [len(set(cons[:, j][cons[:, j] != "N"])) > 1 for j in np.where(core)[0]]
    summary["mito_core_positions"] = int(core.sum())
    summary["mito_core_variable_positions"] = int(sum(variable))
    i, j = np.triu_indices(len(runs), 1)
    same_clade = (clade[i] == clade[j]) & (clade[i] > 0)
    other_clade = (clade[i] != clade[j]) & (clade[i] > 0) & (clade[j] > 0)
    per_kb = diff[i, j] / np.maximum(shared[i, j], 1) * 1000
    summary["mito_differences_per_kb_within_clades_median"] = float(np.median(per_kb[same_clade])) if same_clade.any() else None
    summary["mito_differences_per_kb_between_clades_median"] = float(np.median(per_kb[other_clade])) if other_clade.any() else None
    pd.DataFrame({"run_a": runs.run.to_numpy()[i], "run_b": runs.run.to_numpy()[j],
                  "differences": diff[i, j].astype(int), "shared_core_positions": shared[i, j].astype(int)}
                 ).to_csv(out_dir / "mito_pairs.tsv.gz", sep="\t", index=False)

    # lineage per dataset
    pc = None if sep is None else f"PC{sep + 1}"
    lineage = lineage_table(per_run, "ancestry_index", pc)
    extra = per_run.groupby("dataset", sort=False).agg(
        hom_alt_rate_median=("hom_alt_rate", "median"), het_rate_median=("het_rate", "median"),
        mito_clades=("mito_clade", lambda c: ";".join(f"{k}:{v}" for k, v in c.value_counts().sort_index().items())),
        mito_haplotypes=("mito_haplotype", lambda h: int(h[h > 0].nunique())))
    lineage.merge(extra, left_on="dataset", right_index=True).to_csv(
        out_dir / "lineage_by_dataset.tsv", sep="\t", index=False)

    # H-G3: identity
    expected = expected_same_fish(runs, sheets)
    pair = pair_frame(gp, runs, np.arange(len(runs)), expected)
    within = pair[pair.dataset_a == pair.dataset_b]
    within.to_csv(out_dir / "kinship_within_dataset.tsv.gz", sep="\t", index=False)
    across_same = pair[(pair.dataset_a != pair.dataset_b) & (pair.relation == "same individual")]
    across_same.to_csv(out_dir / "kinship_same_individual_across_datasets.tsv", sep="\t", index=False)
    summary["cross_dataset_pairs_enough_sites"] = int(((pair.dataset_a != pair.dataset_b) & pair.enough_sites).sum())
    identity_summary(within).to_csv(out_dir / "identity_by_dataset.tsv", sep="\t", index=False)

    # sensitivity analyses (post hoc; see the section header above)
    sens = {"min_call": SENSITIVITY_MIN_CALL}
    within_s, n_sites = identity_within_datasets(g, runs, expected, not_paralogue)
    sens["identity_sites_per_dataset"] = n_sites
    within_s.to_csv(out_dir / "sensitivity_kinship_within_dataset.tsv.gz", sep="\t", index=False)
    identity_summary(within_s).assign(sites=lambda t: t.dataset.map(n_sites)).to_csv(
        out_dir / "sensitivity_identity_by_dataset.tsv", sep="\t", index=False)
    controls = {}
    for name, frame in (("primary", within), ("sensitivity", within_s)):
        lab = frame[frame.labelled_same_fish]
        controls[name] = {"pairs": int(len(lab)), "kinship_min": float(lab.kinship.min()),
                          "kinship_max": float(lab.kinship.max()),
                          "discordance_max": float(lab.discordance.max())}
    sens["labelled_same_fish_pairs"] = controls
    keys = ["run_a", "run_b"]
    cols = ["kinship", "discordance", "shared_sites", "relation"]
    merged = within[["dataset_a", "sample_a", "sample_b", *keys, "labelled_same_fish", *cols]].merge(
        within_s[keys + cols], on=keys, suffixes=("_primary", "_sensitivity"))
    flagged = merged[~merged.labelled_same_fish & ((merged.relation_primary == "same individual")
                                                   | (merged.relation_sensitivity == "same individual"))].copy()
    c = controls["sensitivity"]
    flagged["within_labelled_pair_range"] = ((flagged.kinship_sensitivity >= c["kinship_min"])
                                             & (flagged.discordance_sensitivity <= c["discordance_max"]))
    if tpm_dir is not None and len(flagged):
        flagged = pd.concat([flagged, expression_similarity(flagged, tpm_dir)], axis=1)
    flagged.drop(columns="labelled_same_fish").rename(columns={"dataset_a": "dataset"}).to_csv(
        out_dir / "flagged_pairs.tsv", sep="\t", index=False)
    sens["flagged_pairs"] = int(len(flagged))
    sens["flagged_pairs_within_labelled_pair_range"] = int(flagged.within_labelled_pair_range.sum())

    across = identity_across_datasets(g, runs, not_paralogue)
    across.to_csv(out_dir / "sensitivity_across_datasets.tsv", sep="\t", index=False)
    sens["cross_dataset_same_individual_pairs"] = int(across.same_individual_pairs.sum())
    sens["cross_dataset_pairs_enough_sites"] = int(across.pairs_enough_sites.sum())
    sens["cross_dataset_pairs"] = int(across.pairs.sum())

    af = alt_frequency(g)
    lin_sites = not_paralogue & ((g >= 0).mean(0) >= SENSITIVITY_MIN_CALL) & (af > 0) & (af < 1)
    gl = g[:, lin_sites]
    scores_s, evr_s = pca(gl, fit)
    sep_s = separating_component(scores_s, dataset)
    idx_s, diag_s = ancestry_index(gl, na_rows, eu_rows)
    pr = per_run[["dataset", "run"]].copy()
    pr["ancestry_index"] = idx_s
    pc_s = None
    if sep_s is not None:
        pc_s = f"PC{sep_s + 1}"
        pr[pc_s] = scores_s[:, sep_s]
    per_run["ancestry_index_sensitivity"] = idx_s
    lin_s = lineage_table(pr, "ancestry_index", pc_s)
    lin_s.to_csv(out_dir / "sensitivity_lineage_by_dataset.tsv", sep="\t", index=False)
    sens.update({"lineage_sites": int(lin_sites.sum()), "lineage_diagnostic_sites": int(diag_s.sum()),
                 "lineage_pca_explained_variance": [round(float(v), 4) for v in evr_s],
                 "lineage_component": pc_s,
                 "lineage_calls_agree": bool((lin_s.call.to_numpy() == lineage.call.to_numpy()).all()),
                 "ancestry_index_correlation": float(np.corrcoef(idx, idx_s)[0, 1])})
    summary["sensitivity"] = sens

    # exploratory: genetic distance between the fish of each pair of datasets
    individual = genetic_individuals(runs, within_s, controls["sensitivity"]["kinship_min"])
    per_run["genetic_individual"] = individual.astype(int)
    fst = fst_table(g, runs, not_paralogue, individual)
    fst.to_csv(out_dir / "exploratory_fst.tsv", sep="\t", index=False)
    summary["exploratory_fst"] = {"genetic_individuals": int(individual.sum()),
                                  "fst_min": float(fst.fst.min()), "fst_max": float(fst.fst.max())}
    if synthesis is not None:
        import yaml
        pairs_lin = theme_pair_lineage(yaml.safe_load(Path(synthesis).read_text()), lineage, fst)
        pairs_lin.to_csv(out_dir / "theme_pairs_lineage.tsv", sep="\t", index=False)
        summary["theme_pairs_cross_lineage"] = int((pairs_lin.pair == "cross-lineage").sum())
        summary["theme_pairs"] = int(len(pairs_lin))

    per_run.to_csv(out_dir / "runs.tsv", sep="\t", index=False)
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=1))
    return summary


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("reference", help="one transcript per gene, target genes, BED files")
    r.add_argument("--tx2gene", type=Path, required=True)
    r.add_argument("--fasta", type=Path, required=True)
    r.add_argument("--mito", type=Path, required=True)
    r.add_argument("--tpm", nargs="+", help="DATASET=gene_tpm.tsv.gz")
    r.add_argument("--targets-from-sites", type=Path,
                   help="candidate sites (CHROM POS REF ALT): their transcripts are the targets")
    r.add_argument("--out-dir", type=Path, required=True)
    q = sub.add_parser("runlist", help="runs, spots per run and the discovery panel")
    q.add_argument("--sheets", nargs="+", required=True, help="DATASET=sample_sheet.tsv")
    q.add_argument("--target-bases", type=float, default=3e8)
    q.add_argument("--other-bases", type=float, help="sequence per run outside the discovery panel")
    q.add_argument("--panel-size", type=int, default=4)
    q.add_argument("--out", type=Path, required=True)
    a = sub.add_parser("analyse", help="genotypes, lineage, kinship, mitochondria")
    a.add_argument("--runs", type=Path, required=True)
    a.add_argument("--sites", type=Path, required=True)
    a.add_argument("--counts-dir", type=Path, required=True)
    a.add_argument("--sheet-dir", type=Path, required=True)
    a.add_argument("--reference-json", type=Path, required=True)
    a.add_argument("--out-dir", type=Path, required=True)
    a.add_argument("--tpm-dir", type=Path, help="results/de: expression similarity of flagged pairs")
    a.add_argument("--synthesis", type=Path, help="config/synthesis.yaml: lineage of each theme pair")
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    if args.cmd == "reference":
        info = build_reference(args.tx2gene, args.fasta, args.mito,
                               dict(x.split("=", 1) for x in args.tpm) if args.tpm else None,
                               args.out_dir, target_sites=args.targets_from_sites)
        log.info("reference: %s", info)
    elif args.cmd == "runlist":
        t = run_list({k: Path(v) for k, v in (x.split("=", 1) for x in args.sheets)},
                     args.target_bases, args.panel_size, args.other_bases)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        t.to_csv(args.out, sep="\t", index=False)
        log.info("%d runs, %d in the discovery panel", len(t), int(t.panel.sum()))
    else:
        log.info("summary: %s", analyse(args.runs, args.sites, args.counts_dir, args.sheet_dir,
                                        args.reference_json, args.out_dir, args.tpm_dir, args.synthesis))
    return 0


if __name__ == "__main__":
    sys.exit(main())
