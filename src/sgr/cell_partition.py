"""Do Ss4R ohnologue copies divide the gill's cell types, and does that explain their
responses? (DECISIONS.md D-030)

Input: the GSE166686 single-nucleus atlas of the Atlantic salmon gill (West et al. 2021):
eight gene x nucleus count matrices, two fish at each of four states (T1-T3 in fresh water,
T4 24 h after transfer to seawater), counted against ICSASG_v2 with the NCBI annotation.

Steps:
1. Map the atlas genes to the fSalSal1 genes of the ohnologue map through NCBI GeneID.
2. Cluster the nuclei (scanpy: Harmony on sample, Leiden) and find the ionocyte clusters
   from the seawater marker genes of D-011.
3. Profiles: mean counts per 10,000 of every gene in every cluster (fresh-water nuclei), and
   the cluster proportions of every fish.
4. H-C1: share of pairs whose copies are partitioned among clusters beyond the split-half
   reliability of their profiles. H-C2: copy profile similarity against the bulk co-response
   of D-024. H-C3: copy differences predicted from the change in cluster proportions between
   T3 and T4 against the bulk copy differences of the seawater studies.

Every threshold is the one fixed in D-030. Run with the sgr-sc environment.
"""
from __future__ import annotations

import argparse
import gzip
import json
import logging
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse, stats

from sgr import ohnologues

log = logging.getLogger(__name__)
SEED = 20261127
PSEUDO = 0.01
SEAWATER = ("PRJNA816922:SW_control_vs_FW_control", "E-MTAB-8276:SW_vs_FW")
MARKER_PRODUCTS = ("sodium/potassium-transporting ATPase subunit alpha-1",
                   "cystic fibrosis transmembrane conductance regulator I",
                   "cystic fibrosis transmembrane conductance regulator II",
                   "solute carrier family 12 member 2")

# ---------------------------------------------------------------------------- inputs


def sample_info(name: str) -> dict:
    """'GSM5077822_T1-1' -> sample, state T1, fish 1."""
    m = re.match(r"(GSM\d+)_(T\d)-(\d)", name)
    return {"gsm": m.group(1), "state": m.group(2), "fish": int(m.group(3)), "sample": f"{m.group(2)}-{m.group(3)}"}


def read_matrix(path: Path, chunk: int = 2000) -> tuple[sparse.csr_matrix, list[str], list[str]]:
    """A deposited CSV (genes as rows, nuclei as columns) as a nuclei x genes sparse matrix."""
    genes, blocks = [], []
    reader = pd.read_csv(path, index_col=0, chunksize=chunk)
    barcodes = None
    for part in reader:
        if barcodes is None:
            barcodes = list(part.columns)
        genes.extend(part.index.astype(str))
        blocks.append(sparse.csr_matrix(part.to_numpy(dtype=np.float32).T))
    return sparse.hstack(blocks).tocsr(), barcodes, genes


def load_atlas(raw_dir: Path):
    """All samples in one AnnData, genes as the union of the samples (absent genes are 0)."""
    import anndata as ad
    parts = []
    for f in sorted(raw_dir.glob("GSM*.csv.gz")):
        info = sample_info(f.name)
        x, barcodes, genes = read_matrix(f)
        a = ad.AnnData(X=x, obs=pd.DataFrame(index=[f"{info['sample']}_{b}" for b in barcodes]),
                       var=pd.DataFrame(index=genes))
        for k, v in info.items():
            a.obs[k] = v
        parts.append(a)
        log.info("%s: %d nuclei, %d genes", f.name, a.n_obs, a.n_vars)
    atlas = ad.concat(parts, join="outer", fill_value=0)
    atlas.X = sparse.csr_matrix(atlas.X)
    return atlas


def gtf_genes(gtf: Path) -> pd.DataFrame:
    """Gene records of the ICSASG_v2 GTF: gene_id, the name Seurat gives it, GeneID, biotype."""
    rows = []
    with gzip.open(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            gid = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
            m = re.search(r'db_xref "GeneID:(\d+)"', f[8])
            bt = re.search(r'gene_biotype "([^"]+)"', f[8])
            rows.append((gid, gid.replace("_", "-"), m.group(1) if m else None, bt.group(1) if bt else None))
    return pd.DataFrame(rows, columns=["gene_id", "atlas_name", "geneid", "biotype"])


def gene_map(gtf: pd.DataFrame, feature_table: Path) -> pd.DataFrame:
    """Atlas gene name -> fSalSal1 symbol, through GeneID. A GeneID with more than one atlas
    name, and a fSalSal1 symbol with more than one GeneID (or the reverse), are dropped."""
    ft = pd.read_csv(feature_table, sep="\t", dtype=str)
    ft = ft[ft["# feature"] == "gene"][["symbol", "GeneID"]].dropna().drop_duplicates()
    sym_ok = ft.groupby("symbol").GeneID.nunique() == 1
    id_ok = ft.groupby("GeneID").symbol.nunique() == 1
    ft = ft[ft.symbol.map(sym_ok) & ft.GeneID.map(id_ok)]
    g = gtf.dropna(subset=["geneid"])
    g = g[g.geneid.map(g.geneid.value_counts()) == 1]
    m = g.merge(ft, left_on="geneid", right_on="GeneID")
    return m[["atlas_name", "geneid", "symbol", "biotype"]].reset_index(drop=True)


def product_names(feature_table: Path) -> dict[str, str]:
    """fSalSal1 symbol -> RefSeq product name (from the CDS and RNA rows)."""
    ft = pd.read_csv(feature_table, sep="\t", dtype=str)
    ft = ft[ft["# feature"] != "gene"].dropna(subset=["symbol", "name"])
    return ft.drop_duplicates("symbol").set_index("symbol")["name"].to_dict()


def marker_symbols(feature_table: Path, products=MARKER_PRODUCTS) -> list[str]:
    ft = pd.read_csv(feature_table, sep="\t", dtype=str)
    hit = ft[ft["name"].isin(products)]
    return sorted(set(hit.symbol.dropna()))

# ---------------------------------------------------------------------------- clusters


def cluster(atlas, min_genes: int = 200, max_quantile: float = 0.995, min_cells: int = 10,
            n_hvg: int = 2000, n_pcs: int = 30, n_neighbors: int = 15, resolution: float = 1.0):
    """QC, normalisation and Leiden clusters on a Harmony embedding (D-030)."""
    import scanpy as sc
    a = atlas.copy()
    a.obs["n_genes"] = np.asarray((a.X > 0).sum(1)).ravel()
    upper = np.quantile(a.obs.n_genes, max_quantile)
    a = a[(a.obs.n_genes >= min_genes) & (a.obs.n_genes <= upper)].copy()
    sc.pp.filter_genes(a, min_cells=min_cells)
    a.layers["counts"] = a.X.copy()
    sc.pp.normalize_total(a, target_sum=1e4)
    a.layers["cp10k"] = a.X.copy()
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=n_hvg, flavor="seurat", batch_key="sample")
    b = a[:, a.var.highly_variable].copy()
    sc.pp.scale(b, max_value=10)
    sc.tl.pca(b, n_comps=n_pcs, random_state=0)
    sc.external.pp.harmony_integrate(b, "sample", random_state=0)
    # exact neighbours: the approximate (pynndescent) path fails with these library versions
    sc.pp.neighbors(b, n_neighbors=n_neighbors, use_rep="X_pca_harmony", random_state=0, transformer="sklearn")
    sc.tl.leiden(b, resolution=resolution, random_state=0, flavor="leidenalg", key_added="cluster")
    sc.tl.umap(b, random_state=0)
    a.obs["cluster"] = b.obs["cluster"].astype(str).values
    a.obsm["X_umap"] = b.obsm["X_umap"]
    return a


def marker_score(a, markers: list[str]) -> np.ndarray:
    """Mean z-scored log expression of the marker genes in each nucleus."""
    present = [m for m in markers if m in a.var_names]
    x = a[:, present].X
    x = x.toarray() if sparse.issparse(x) else np.asarray(x)
    sd = x.std(0)
    z = (x - x.mean(0)) / np.where(sd > 0, sd, 1)
    return z.mean(1)


def ionocyte_clusters(score_by_cluster: pd.Series, share: float = 0.5) -> list[str]:
    """Clusters whose mean marker score is at least ``share`` of the highest cluster's."""
    top = score_by_cluster.max()
    return sorted(score_by_cluster.index[score_by_cluster >= share * top]) if top > 0 else []

# ---------------------------------------------------------------------------- profiles


def mean_by_group(x: sparse.spmatrix, groups: np.ndarray, order: list[str]) -> np.ndarray:
    """Mean of the rows of ``x`` in each group (groups x columns)."""
    out = np.zeros((len(order), x.shape[1]))
    for i, g in enumerate(order):
        rows = np.where(groups == g)[0]
        if len(rows):
            out[i] = np.asarray(x[rows].mean(0)).ravel()
    return out


def proportions(obs: pd.DataFrame, clusters: list[str]) -> pd.DataFrame:
    """Share of each fish's nuclei (in the used clusters) that falls in each cluster."""
    use = obs[obs.cluster.isin(clusters)]
    t = pd.crosstab(use["sample"], use.cluster).reindex(columns=clusters, fill_value=0)
    return t.div(t.sum(axis=1), axis=0)


def composition_lfc(mu: pd.DataFrame, pi_from: pd.Series, pi_to: pd.Series, pseudo: float = PSEUDO) -> pd.Series:
    """log2 change of a gene's expression from cluster proportions alone:
    log2[(sum_c pi_to(c) mu(g, c) + pseudo) / (sum_c pi_from(c) mu(g, c) + pseudo)]."""
    cols = list(mu.columns)
    num = mu[cols].to_numpy() @ pi_to.reindex(cols).fillna(0).to_numpy() + pseudo
    den = mu[cols].to_numpy() @ pi_from.reindex(cols).fillna(0).to_numpy() + pseudo
    return pd.Series(np.log2(num / den), index=mu.index)


def row_pearson(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Pearson correlation of matching rows of two matrices."""
    am, bm = a - a.mean(1, keepdims=True), b - b.mean(1, keepdims=True)
    den = np.sqrt((am ** 2).sum(1) * (bm ** 2).sum(1))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, (am * bm).sum(1) / den, np.nan)


def partial_spearman(x: np.ndarray, y: np.ndarray, covariates: np.ndarray) -> tuple[float, float, int]:
    """Spearman correlation of x and y after regressing the ranks of both on the ranks of the
    covariates. Returns (rho, two-sided p, n)."""
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(covariates).all(1)
    rx, ry = stats.rankdata(x[ok]), stats.rankdata(y[ok])
    rc = np.column_stack([stats.rankdata(c) for c in covariates[ok].T] + [np.ones(ok.sum())])
    ex = rx - rc @ np.linalg.lstsq(rc, rx, rcond=None)[0]
    ey = ry - rc @ np.linalg.lstsq(rc, ry, rcond=None)[0]
    r = float(np.corrcoef(ex, ey)[0, 1])
    n = int(ok.sum())
    df = n - 2 - covariates.shape[1]
    t = r * np.sqrt(df / max(1e-12, 1 - r ** 2))
    return r, float(2 * stats.t.sf(abs(t), df)), n


def bootstrap_share(flags: np.ndarray, n_boot: int, rng: np.random.Generator) -> tuple[float, float]:
    shares = [flags[rng.integers(0, len(flags), len(flags))].mean() for _ in range(n_boot)]
    return float(np.quantile(shares, 0.025)), float(np.quantile(shares, 0.975))

# ---------------------------------------------------------------------------- analysis


def load_pairs(results: Path) -> pd.DataFrame:
    pairs = pd.read_csv(results / "ohnologues" / "ss4r_pairs.tsv.gz", sep="\t")
    sep = pd.read_csv(results / "ohnologues" / "separability.tsv.gz", sep="\t")[["gene_a", "gene_b", "separable"]]
    prof = pd.read_csv(results / "ohnologues" / "profile_correlation.tsv.gz", sep="\t")[
        ["gene_a", "gene_b", "profile_correlation"]]
    p = pairs.merge(sep, on=["gene_a", "gene_b"], how="left").merge(prof, on=["gene_a", "gene_b"], how="left")
    p["separable"] = p.separable.fillna(False).astype(bool)
    return p


def analyse(atlas, gmap: pd.DataFrame, markers: list[str], results: Path, de_root: Path,
            datasets: list[str], out_dir: Path, n_perm: int = 10000, n_boot: int = 1000,
            min_cluster: int = 50, min_umis: int = 50, min_nuclei: int = 20,
            products: dict[str, str] | None = None) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    summary: dict = {"nuclei_deposited": int(atlas.n_obs), "genes_deposited": int(atlas.n_vars),
                     "genes_mapped_to_fsalsal1": int(gmap.atlas_name.isin(atlas.var_names).sum())}

    a = cluster(atlas)
    summary["nuclei_after_qc"] = int(a.n_obs)
    summary["genes_after_qc"] = int(a.n_vars)
    sizes = a.obs.cluster.value_counts()
    used = sorted(sizes.index[sizes >= min_cluster], key=lambda c: int(c))
    summary["clusters"] = int(len(sizes))
    summary["clusters_used"] = int(len(used))

    # ionocyte clusters
    name_of = dict(zip(gmap.symbol, gmap.atlas_name))
    marker_names = [name_of[m] for m in markers if m in name_of]
    a.obs["ionocyte_score"] = marker_score(a, marker_names)
    score = a.obs.groupby("cluster").ionocyte_score.mean().reindex(used)
    iono = ionocyte_clusters(score)
    summary["ionocyte_markers"] = {"fsalsal1": markers, "in_atlas": marker_names}
    summary["ionocyte_clusters"] = iono

    # profiles (fresh-water nuclei) and proportions
    cp10k = a.layers["cp10k"]
    fw = a.obs.state.isin(["T1", "T2", "T3"]).to_numpy()
    groups = a.obs.cluster.to_numpy()
    mu_all = pd.DataFrame(mean_by_group(cp10k[fw], groups[fw], used).T, index=a.var_names, columns=used)
    mu_f = {}
    for fish in (1, 2):
        rows = fw & (a.obs.fish == fish).to_numpy()
        mu_f[fish] = pd.DataFrame(mean_by_group(cp10k[rows], groups[rows], used).T, index=a.var_names, columns=used)
    prop = proportions(a.obs, used)
    prop.to_csv(out_dir / "proportions.tsv", sep="\t")
    state_of = a.obs.drop_duplicates("sample").set_index("sample").state
    pi = prop.groupby(state_of.reindex(prop.index).values).mean()

    # cluster table, with the most specific genes of each cluster
    counts = a.layers["counts"]
    label = gmap.set_index("atlas_name").symbol.map(products or {}).dropna()
    rows = []
    for c in used:
        inside = groups == c
        m_in = np.asarray(cp10k[inside].mean(0)).ravel()
        m_out = np.asarray(cp10k[~inside].mean(0)).ravel()
        fold = np.log2((m_in + 0.1) / (m_out + 0.1))
        top = np.argsort(-fold)[:8]
        rows.append({"cluster": c, "nuclei": int(inside.sum()),
                     **{f"nuclei_{s}": int((inside & (a.obs["sample"] == s).to_numpy()).sum())
                        for s in sorted(a.obs["sample"].unique())},
                     "ionocyte_score": float(score[c]), "ionocyte": c in iono,
                     "share_T3": float(pi.loc["T3", c]), "share_T4": float(pi.loc["T4", c]),
                     "top_genes": "; ".join(f"{a.var_names[i]} ({label.get(a.var_names[i], '-')})"
                                            for i in top)})
    ctab = pd.DataFrame(rows)
    ctab.to_csv(out_dir / "clusters.tsv", sep="\t", index=False)
    summary["ionocyte_share_T3"] = float(pi.loc["T3", iono].sum()) if iono else None
    summary["ionocyte_share_T4"] = float(pi.loc["T4", iono].sum()) if iono else None

    # gene-level quantities, indexed by fSalSal1 symbol
    gm = gmap[gmap.atlas_name.isin(a.var_names)].set_index("atlas_name")
    sym = gm.symbol
    umis = pd.Series(np.asarray(counts.sum(0)).ravel(), index=a.var_names)
    nuclei = pd.Series(np.asarray((counts > 0).sum(0)).ravel(), index=a.var_names)
    st = a.obs.state.to_numpy()
    pseudo_t3 = pd.Series(np.asarray(cp10k[st == "T3"].mean(0)).ravel(), index=a.var_names)
    pseudo_t4 = pd.Series(np.asarray(cp10k[st == "T4"].mean(0)).ravel(), index=a.var_names)
    lfc_sn = np.log2((pseudo_t4 + PSEUDO) / (pseudo_t3 + PSEUDO))
    lfc_comp = composition_lfc(mu_all, pi.loc["T3"], pi.loc["T4"])
    genes = pd.DataFrame({"atlas_name": gm.index, "symbol": sym.values}).set_index("symbol")
    for col, s in (("umis", umis), ("nuclei", nuclei), ("lfc_sn", lfc_sn), ("lfc_comp", lfc_comp),
                   ("mean_cp10k_fw", mu_all.mean(1))):
        genes[col] = s.reindex(genes.atlas_name).to_numpy()
    prof_sym = mu_all.loc[genes.atlas_name].set_axis(genes.index)
    prof_sym.round(4).to_csv(out_dir / "cluster_profiles.tsv.gz", sep="\t")

    # pairs
    pairs = load_pairs(results)
    p = pairs[pairs.separable & pairs.gene_a.isin(genes.index) & pairs.gene_b.isin(genes.index)].copy()
    ga, gb = genes.loc[p.gene_a], genes.loc[p.gene_b]
    p["eligible"] = ((ga.umis.to_numpy() >= min_umis) & (gb.umis.to_numpy() >= min_umis)
                     & (ga.nuclei.to_numpy() >= min_nuclei) & (gb.nuclei.to_numpy() >= min_nuclei))
    p = p[p.eligible].reset_index(drop=True)
    ga, gb = genes.loc[p.gene_a], genes.loc[p.gene_b]
    la = np.log1p(mu_all.loc[ga.atlas_name].to_numpy())
    lb = np.log1p(mu_all.loc[gb.atlas_name].to_numpy())
    p["copy_similarity"] = row_pearson(la, lb)
    rel = {}
    for side, g in (("a", ga), ("b", gb)):
        rel[side] = row_pearson(np.log1p(mu_f[1].loc[g.atlas_name].to_numpy()),
                                np.log1p(mu_f[2].loc[g.atlas_name].to_numpy()))
        p[f"reliability_{side}"] = rel[side]
    p["partitioned"] = p.copy_similarity < np.fmin(rel["a"], rel["b"])
    p["top_cluster_a"] = np.array(used)[la.argmax(1)]
    p["top_cluster_b"] = np.array(used)[lb.argmax(1)]
    if iono:
        ia = [used.index(c) for c in iono]
        p["ionocyte_share_a"] = mu_all.loc[ga.atlas_name].to_numpy()[:, ia].sum(1) / mu_all.loc[ga.atlas_name].to_numpy().sum(1)
        p["ionocyte_share_b"] = mu_all.loc[gb.atlas_name].to_numpy()[:, ia].sum(1) / mu_all.loc[gb.atlas_name].to_numpy().sum(1)
    p["log_mean_cp10k"] = (np.log10(ga.mean_cp10k_fw.to_numpy() + 1e-3) + np.log10(gb.mean_cp10k_fw.to_numpy() + 1e-3)) / 2
    p["delta_comp"] = ga.lfc_comp.to_numpy() - gb.lfc_comp.to_numpy()
    p["delta_sn"] = ga.lfc_sn.to_numpy() - gb.lfc_sn.to_numpy()
    p["delta_within"] = p.delta_sn - p.delta_comp
    summary["eligible_pairs"] = int(len(p))

    # H-C1
    ok = p.copy_similarity.notna() & p.reliability_a.notna() & p.reliability_b.notna()
    flags = p.partitioned[ok].to_numpy()
    lo, hi = bootstrap_share(flags, n_boot, rng)
    summary["H_C1"] = {"pairs": int(ok.sum()), "partitioned": int(flags.sum()),
                       "share": float(flags.mean()), "ci95": [lo, hi],
                       "different_top_cluster": float((p.top_cluster_a != p.top_cluster_b)[ok].mean()),
                       "copy_similarity_median": float(p.copy_similarity[ok].median()),
                       "reliability_median": float(np.nanmedian(np.r_[p.reliability_a[ok], p.reliability_b[ok]]))}

    # H-C2
    r, pval, n = partial_spearman(p.copy_similarity.to_numpy(), p.profile_correlation.to_numpy(),
                                  np.column_stack([p.log_mean_cp10k.to_numpy(), p.identity.to_numpy()]))
    summary["H_C2"] = {"pairs": n, "partial_rho": r, "p_two_sided": pval,
                       "raw_rho": ohnologues.spearman(p.copy_similarity.to_numpy(), p.profile_correlation.to_numpy()),
                       "holds": bool(r > 0 and pval < 0.05)}

    # H-C3
    tables = ohnologues.load_contrasts(de_root, datasets)
    tests = []
    for name, table in tables.items():
        va, vb = ohnologues.pair_matrix(p, table, "log2FC_mle", 20)
        bulk = va - vb
        p[f"delta_bulk:{name}"] = bulk
        for part in ("delta_comp", "delta_sn", "delta_within"):
            if part != "delta_comp" and name not in SEAWATER:
                continue
            res = ohnologues.swap_test(p[part].to_numpy(), bulk, n_perm, rng)
            tests.append({"contrast": name, "predictor": part, "seawater": name in SEAWATER, **res})
    tt = pd.DataFrame(tests)
    comp = tt[tt.predictor == "delta_comp"].copy()
    comp["rank"] = comp.rho.rank(ascending=False, method="min").astype(int)
    tt = tt.merge(comp[["contrast", "predictor", "rank"]], on=["contrast", "predictor"], how="left")
    tt.to_csv(out_dir / "contrast_tests.tsv", sep="\t", index=False)
    sw = comp.set_index("contrast").loc[list(SEAWATER)]

    # positive control: gene level
    pos = {}
    for name in SEAWATER:
        t = tables[name]
        t = t[t.baseMean >= 20]
        common = genes.index.intersection(t.index)
        pos[name] = ohnologues.spearman(genes.loc[common, "lfc_comp"].to_numpy(), t.loc[common, "log2FC_mle"].to_numpy())
    # direction: replicated seawater pairs
    rep = pd.read_csv(results / "ohnologues" / "replicated_divergent_pairs.tsv", sep="\t")
    rep = rep[(rep.contrast_a == SEAWATER[0]) & (rep.contrast_b == SEAWATER[1])].drop_duplicates(["gene_a", "gene_b"])
    rep = rep.merge(p[["gene_a", "gene_b", "delta_comp", f"delta_bulk:{SEAWATER[0]}", f"delta_bulk:{SEAWATER[1]}"]],
                    on=["gene_a", "gene_b"])
    bulk_sign = np.sign(rep[f"delta_bulk:{SEAWATER[0]}"] + rep[f"delta_bulk:{SEAWATER[1]}"])
    agree = int((np.sign(rep.delta_comp) == bulk_sign).sum())
    binom = stats.binomtest(agree, len(rep), 0.5, alternative="greater") if len(rep) else None
    rep.to_csv(out_dir / "replicated_seawater_pairs.tsv", sep="\t", index=False)
    summary["H_C3"] = {
        "positive_control_gene_rho": pos,
        "positive_control_holds": bool(all(v > 0 for v in pos.values())),
        "rho": {c: float(sw.loc[c, "rho"]) for c in SEAWATER},
        "p_two_sided": {c: float(sw.loc[c, "p_two_sided"]) for c in SEAWATER},
        "pairs": {c: int(sw.loc[c, "pairs"]) for c in SEAWATER},
        "rank_of_24": {c: int(sw.loc[c, "rank"]) for c in SEAWATER},
        "contrasts": int(len(comp)),
        "replicated_pairs_in_atlas": int(len(rep)), "replicated_pairs_same_sign": agree,
        "binomial_p_one_sided": float(binom.pvalue) if binom else None,
    }
    h = summary["H_C3"]
    h["holds"] = bool(h["positive_control_holds"]
                      and all(h["rho"][c] > 0 and h["p_two_sided"][c] < 0.05 for c in SEAWATER)
                      and all(h["rank_of_24"][c] <= 6 for c in SEAWATER)
                      and binom is not None and binom.pvalue < 0.05)
    dec = tt[tt.seawater].pivot(index="contrast", columns="predictor", values="rho")
    summary["decomposition_rho"] = {c: {k: float(v) for k, v in dec.loc[c].items()} for c in dec.index}

    # descriptive (added after the pre-registered results were seen)
    desc = {"identity_vs_copy_similarity_rho": ohnologues.spearman(p.identity.to_numpy(), p.copy_similarity.to_numpy())}
    key = set(zip(rep.gene_a, rep.gene_b))
    isrep = np.array([(x, y) in key for x, y in zip(p.gene_a, p.gene_b)]) & ok.to_numpy()
    others = ok.to_numpy() & ~isrep
    table = [[int(p.partitioned[isrep].sum()), int((~p.partitioned[isrep]).sum())],
             [int(p.partitioned[others].sum()), int((~p.partitioned[others]).sum())]]
    desc["partitioned_share_replicated_seawater_pairs"] = float(p.partitioned[isrep].mean())
    desc["partitioned_share_other_pairs"] = float(p.partitioned[others].mean())
    desc["fisher_p_two_sided"] = float(stats.fisher_exact(table).pvalue)
    desc["atlas_vs_bulk_gene_rho"] = {}
    for name in SEAWATER:
        t = tables[name]
        t = t[t.baseMean >= 20]
        common = genes.index.intersection(t.index)
        desc["atlas_vs_bulk_gene_rho"][name] = ohnologues.spearman(genes.loc[common, "lfc_sn"].to_numpy(),
                                                                    t.loc[common, "log2FC_mle"].to_numpy())
    summary["descriptive"] = desc

    # exploratory (post hoc): the copies' share of expression in ionocytes against the bulk copy
    # differences of every contrast, and the genes' ionocyte share against their fold changes
    if iono:
        gshare = (prof_sym[iono].sum(axis=1) / prof_sym.sum(axis=1).replace(0, np.nan))
        d_iono = (p.ionocyte_share_a - p.ionocyte_share_b).to_numpy()
        rows = []
        for name, table_ in tables.items():
            res = ohnologues.swap_test(d_iono, p[f"delta_bulk:{name}"].to_numpy(), n_perm, rng)
            t = table_[table_.baseMean >= 20]
            common = gshare.dropna().index.intersection(t.index)
            rows.append({"contrast": name, "pairs": res["pairs"], "pair_rho": res["rho"],
                         "pair_p_two_sided": res["p_two_sided"], "genes": int(len(common)),
                         "gene_rho": ohnologues.spearman(gshare[common].to_numpy(), t.loc[common, "log2FC_mle"].to_numpy())})
        pd.DataFrame(rows).sort_values("pair_rho").to_csv(out_dir / "exploratory_ionocyte_share.tsv", sep="\t",
                                                          index=False)
    p.to_csv(out_dir / "pairs.tsv.gz", sep="\t", index=False)
    genes.to_csv(out_dir / "genes.tsv.gz", sep="\t")
    # coordinates for the figure
    pd.DataFrame({"umap1": a.obsm["X_umap"][:, 0], "umap2": a.obsm["X_umap"][:, 1],
                  "cluster": a.obs.cluster.values, "sample": a.obs["sample"].values,
                  "ionocyte_score": a.obs.ionocyte_score.values}).round(4).to_csv(
        out_dir / "umap.tsv.gz", sep="\t", index=False)
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=1, default=float))
    return summary


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--raw-dir", type=Path, required=True, help="the extracted GSE166686_RAW.tar")
    ap.add_argument("--gtf", type=Path, required=True, help="GCF_000233375.1 genomic GTF")
    ap.add_argument("--feature-table", type=Path, required=True, help="fSalSal1 feature table")
    ap.add_argument("--synthesis", type=Path, default=Path("config/synthesis.yaml"))
    ap.add_argument("--results", type=Path, default=Path("results"))
    ap.add_argument("--out-dir", type=Path, default=Path("results/cell_partition"))
    ap.add_argument("--permutations", type=int, default=10000)
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    import yaml
    cfg = yaml.safe_load(open(args.synthesis))
    atlas = load_atlas(args.raw_dir)
    gmap = gene_map(gtf_genes(args.gtf), args.feature_table)
    markers = marker_symbols(args.feature_table)
    summary = analyse(atlas, gmap, markers, args.results, args.results / "de",
                      [d["id"] for d in cfg["datasets"]], args.out_dir, args.permutations,
                      products=product_names(args.feature_table))
    log.info("summary: %s", json.dumps(summary, default=float))
    return 0


if __name__ == "__main__":
    sys.exit(main())
