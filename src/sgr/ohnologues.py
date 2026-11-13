"""Ss4R ohnologue pairs of Atlantic salmon, and how the two copies respond (DECISIONS.md D-024).

The map: one protein per gene from the RefSeq annotation, all-against-all DIAMOND hits,
collinear blocks from MCScanX, and northern pike as the outgroup that dates a duplication to
after the salmonid-pike split. The analysis: separability of the two copies in simulated
reads, co-response across the phase-1 contrasts, and the reproducibility of copy-specific
responses between independent studies. Every rule and threshold is the one fixed in D-024.
"""
from __future__ import annotations

import argparse
import gzip
import json
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

log = logging.getLogger(__name__)
DESIGNS = ("se101", "pe150", "tag101")
M8 = ["query", "subject", "pident", "length", "mismatch", "gapopen", "qstart", "qend", "sstart",
      "send", "evalue", "bitscore", "qlen", "slen"]

# ---------------------------------------------------------------------------- inputs


def longest_proteins(feature_table: Path) -> pd.DataFrame:
    """One row per protein-coding gene: its position and its longest protein."""
    ft = pd.read_csv(feature_table, sep="\t", low_memory=False).rename(columns={"# feature": "feature"})
    genes = ft[(ft.feature == "gene") & (ft["class"] == "protein_coding")]
    genes = genes[["symbol", "GeneID", "chromosome", "genomic_accession", "start", "end", "strand", "name"]]
    cds = ft[(ft.feature == "CDS") & ft.product_accession.notna()]
    cds = cds.sort_values(["GeneID", "product_length", "product_accession"], ascending=[True, False, True])
    cds = cds.drop_duplicates("GeneID")[["GeneID", "product_accession", "product_length"]]
    out = genes.merge(cds, on="GeneID", how="inner").rename(
        columns={"symbol": "gene", "name": "product", "product_accession": "protein",
                 "product_length": "protein_length"})
    return out.drop_duplicates("gene").reset_index(drop=True)


def write_proteins(genes: pd.DataFrame, protein_faa: Path, out: Path, prefix: str = "") -> int:
    """FASTA of the chosen proteins, named by gene."""
    name = dict(zip(genes.protein, genes.gene))
    n, keep = 0, False
    with gzip.open(protein_faa, "rt") as fh, open(out, "w") as fo:
        for line in fh:
            if line.startswith(">"):
                acc = line[1:].split()[0]
                keep = acc in name
                if keep:
                    fo.write(f">{prefix}{name[acc]}\n")
                    n += 1
            elif keep:
                fo.write(line)
    return n


def chromosome_label(chrom) -> str | None:
    """MCScanX wants a two-letter species prefix; unplaced scaffolds and MT are left out."""
    c = str(chrom)
    return f"ss{int(c):02d}" if c.isdigit() else None


def mcscanx_input(genes: pd.DataFrame, hits: pd.DataFrame, prefix: Path, max_hits: int = 5) -> dict:
    g = genes.assign(chr=genes.chromosome.map(chromosome_label)).dropna(subset=["chr"])
    g[["chr", "gene", "start", "end"]].to_csv(f"{prefix}.gff", sep="\t", index=False, header=False)
    placed = set(g.gene)
    h = hits[(hits["query"] != hits.subject) & hits["query"].isin(placed) & hits.subject.isin(placed)]
    h = h.sort_values(["query", "bitscore"], ascending=[True, False]).drop_duplicates(["query", "subject"])
    h = h.groupby("query", sort=False).head(max_hits)
    h[M8[:12]].to_csv(f"{prefix}.blast", sep="\t", index=False, header=False)
    return {"genes_on_chromosomes": int(len(g)), "hit_pairs_for_mcscanx": int(len(h))}


def read_hits(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", header=None, names=M8)


def read_collinearity(path: Path) -> pd.DataFrame:
    """Anchor pairs of every MCScanX block."""
    rows, block, chrs = [], None, None
    with open(path) as fh:
        for line in fh:
            if line.startswith("## Alignment"):
                head = line.split()
                block = int(head[2].rstrip(":"))
                chrs = head[-2].split("&")
            elif not line.startswith("#") and block is not None:
                parts = line.split("\t")
                rows.append({"block": block, "chr_a": chrs[0], "chr_b": chrs[1],
                             "gene_a": parts[1].strip(), "gene_b": parts[2].strip()})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------- the map


def best_pair_hits(hits: pd.DataFrame) -> dict[frozenset, tuple[float, float]]:
    """Best (bit score, percent identity) between two genes, over both directions."""
    h = hits[hits["query"] != hits.subject].sort_values("bitscore", ascending=False)
    out: dict[frozenset, tuple[float, float]] = {}
    for q, s, b, p in zip(h["query"], h.subject, h.bitscore, h.pident):
        k = frozenset((q, s))
        if k not in out:
            out[k] = (float(b), float(p))
    return out


def best_outgroup(hits: pd.DataFrame) -> pd.DataFrame:
    """For every query, its best outgroup hit: subject, bit score and identity."""
    h = hits.sort_values(["query", "bitscore"], ascending=[True, False]).drop_duplicates("query")
    return h.set_index("query")[["subject", "bitscore", "pident"]]


def one_to_one(anchors: pd.DataFrame) -> pd.DataFrame:
    """Each gene keeps the partner with the highest bit score (greedy, best pairs first)."""
    used, keep = set(), []
    for i, a, b in zip(anchors.index, anchors.gene_a, anchors.gene_b):
        if a in used or b in used or a == b:
            continue
        used.update((a, b))
        keep.append(i)
    return anchors.loc[keep]


def ss4r_pairs(anchors: pd.DataFrame, self_hits: pd.DataFrame, pike_hits: pd.DataFrame,
               genes: pd.DataFrame) -> pd.DataFrame:
    """Apply the rules of D-024 to MCScanX anchor pairs."""
    pair_hit = best_pair_hits(self_hits)
    a = anchors.copy()
    stats = [pair_hit.get(frozenset((x, y)), (np.nan, np.nan)) for x, y in zip(a.gene_a, a.gene_b)]
    a["bitscore"] = [s[0] for s in stats]
    a["identity"] = [s[1] for s in stats]
    a = a.dropna(subset=["bitscore"]).sort_values("bitscore", ascending=False)
    a = one_to_one(a.drop_duplicates(["gene_a", "gene_b"]))
    pike = best_outgroup(pike_hits)
    for side in ("a", "b"):
        g = a[f"gene_{side}"]
        a[f"pike_{side}"] = g.map(pike.subject)
        a[f"identity_{side}_pike"] = g.map(pike.pident)
        a[f"bitscore_{side}_pike"] = g.map(pike.bitscore)
    a["same_pike_hit"] = a.pike_a.notna() & (a.pike_a == a.pike_b)
    a["closer_than_pike"] = (a.identity > a.identity_a_pike) & (a.identity > a.identity_b_pike)
    a["closer_than_pike_bitscore"] = (a.bitscore > a.bitscore_a_pike) & (a.bitscore > a.bitscore_b_pike)
    a["ss4r"] = a.same_pike_hit & a.closer_than_pike
    info = genes.set_index("gene")
    for side in ("a", "b"):
        g = a[f"gene_{side}"]
        a[f"product_{side}"] = g.map(info["product"])
        a[f"start_{side}"] = g.map(info.start)
    return a.reset_index(drop=True)


def block_table(pairs: pd.DataFrame) -> pd.DataFrame:
    g = pairs.groupby("block")
    out = g.agg(chr_a=("chr_a", "first"), chr_b=("chr_b", "first"), anchor_pairs=("gene_a", "size"),
                ss4r_pairs=("ss4r", "sum"), median_identity=("identity", "median")).reset_index()
    out["call"] = np.where(out.ss4r_pairs >= out.anchor_pairs / 2, "Ss4R", "other")
    return out


# ---------------------------------------------------------------------------- separability


def simulate_reads(seqs: dict[str, str], design: str, n: int, rng: np.random.Generator,
                   error: float = 0.005) -> tuple[list[str], list[str] | None]:
    """Reads from each sequence: 'se101' anywhere, 'pe150' pairs from 300 nt fragments, or
    'tag101' single reads that start in the last 500 nt (3'-end libraries). Sense strand,
    with substitution errors at rate ``error``."""
    comp = str.maketrans("ACGTN", "TGCAN")

    def mutate(read: str) -> str:
        k = rng.binomial(len(read), error)
        if not k:
            return read
        chars = list(read)
        for pos in rng.integers(0, len(read), size=k):
            chars[pos] = "ACGT"[int(rng.integers(0, 4))]
        return "".join(chars)

    r1: list[str] = []
    r2: list[str] | None = [] if design == "pe150" else None
    for name, seq in seqs.items():
        seq = seq.upper()
        length = len(seq)
        if design == "pe150":
            frag = min(300, length)
            if frag < 150:
                continue
            starts = rng.integers(0, length - frag + 1, size=n)
            for k, s0 in enumerate(starts):
                f = seq[s0:s0 + frag]
                r1.append(f"@{name}:{k}/1\n{mutate(f[:150])}\n+\n{'I' * 150}\n")
                r2.append(f"@{name}:{k}/2\n{mutate(f[-150:].translate(comp)[::-1])}\n+\n{'I' * 150}\n")
        elif design in ("se101", "tag101"):
            if length < 101:
                continue
            lo = max(0, length - 500) if design == "tag101" else 0
            starts = rng.integers(lo, length - 100, size=n)
            for k, s0 in enumerate(starts):
                r1.append(f"@{name}:{k}/1\n{mutate(seq[s0:s0 + 101])}\n+\n{'I' * 101}\n")
        else:
            raise ValueError(design)
    return r1, r2


def cross_assignment(quant_sf: Path, tx2gene: pd.Series, source: pd.Series, partner: pd.Series) -> pd.DataFrame:
    """Share of the reads of each source gene that Salmon gave to its partner gene."""
    q = pd.read_csv(quant_sf, sep="\t", usecols=["Name", "NumReads"]).set_index("Name").NumReads
    by_gene = q.groupby(tx2gene.reindex(q.index).values).sum()
    own = by_gene.reindex(source.values).fillna(0).to_numpy()
    other = by_gene.reindex(partner.values).fillna(0).to_numpy()
    with np.errstate(divide="ignore", invalid="ignore"):
        share = np.where(own + other > 0, other / (own + other), np.nan)
    return pd.DataFrame({"source": source.values, "partner": partner.values, "reads_own": own,
                         "reads_partner": other, "cross_share": share})


# ---------------------------------------------------------------------------- responses


def load_contrasts(de_root: Path, datasets: list[str]) -> dict[str, pd.DataFrame]:
    """DESeq2 tables of the main analyses, keyed 'dataset:contrast', indexed by gene."""
    out = {}
    for ds in datasets:
        for f in sorted((de_root / ds).glob("de_*.tsv.gz")):
            name = f.name[3:-7]
            out[f"{ds}:{name}"] = pd.read_csv(f, sep="\t").set_index("gene_id")
    return out


def pair_matrix(pairs: pd.DataFrame, table: pd.DataFrame, column: str, min_mean: float = 20) -> tuple[np.ndarray, np.ndarray]:
    """Values of both copies in one contrast; NaN where either copy has baseMean < min_mean."""
    a = table.reindex(pairs.gene_a.values)
    b = table.reindex(pairs.gene_b.values)
    ok = (a.baseMean.to_numpy() >= min_mean) & (b.baseMean.to_numpy() >= min_mean)
    va = np.where(ok, a[column].to_numpy(dtype=float), np.nan)
    vb = np.where(ok, b[column].to_numpy(dtype=float), np.nan)
    return va, vb


def profile_correlation(xa: np.ndarray, xb: np.ndarray, min_contrasts: int = 12) -> np.ndarray:
    """Pearson correlation of the two copies' statistics across contrasts (rows are pairs)."""
    ok = np.isfinite(xa) & np.isfinite(xb)
    n = ok.sum(1)
    a = np.where(ok, xa, np.nan)
    b = np.where(ok, xb, np.nan)
    with np.errstate(invalid="ignore"):
        am, bm = a - np.nanmean(a, 1, keepdims=True), b - np.nanmean(b, 1, keepdims=True)
        num = np.nansum(am * bm, 1)
        den = np.sqrt(np.nansum(am ** 2, 1) * np.nansum(bm ** 2, 1))
        r = np.where((n >= min_contrasts) & (den > 0), num / den, np.nan)
    return r


def spearman(x: np.ndarray, y: np.ndarray) -> float:
    from scipy.stats import rankdata
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 3:
        return float("nan")
    rx, ry = rankdata(x[ok]), rankdata(y[ok])
    return float(np.corrcoef(rx, ry)[0, 1])


def swap_test(delta_a: np.ndarray, delta_b: np.ndarray, n_perm: int, rng: np.random.Generator) -> dict:
    """Spearman correlation of copy differences between two studies, with a permutation
    p-value from swapping the copy labels within pairs in the second study (sign flips)."""
    ok = np.isfinite(delta_a) & np.isfinite(delta_b)
    x, y = delta_a[ok], delta_b[ok]
    if len(x) < 10:
        return {"pairs": int(len(x)), "rho": float("nan"), "p_two_sided": float("nan")}
    from scipy.stats import rankdata
    rho = spearman(x, y)
    rx = rankdata(x)
    rx = (rx - rx.mean()) / rx.std()
    null = np.empty(n_perm)
    for i in range(n_perm):
        ry = rankdata(y * rng.choice([-1.0, 1.0], size=len(y)))
        null[i] = float(np.mean(rx * (ry - ry.mean()) / ry.std()))
    p = (1 + int((np.abs(null) >= abs(rho)).sum())) / (n_perm + 1)
    return {"pairs": int(len(x)), "rho": rho, "p_two_sided": p,
            "null_sd": float(null.std()), "null_abs_max": float(np.abs(null).max())}


def expression_dominance(pairs: pd.DataFrame, tpm: dict[str, pd.Series], min_tpm: float = 1.0) -> pd.DataFrame:
    """Positive control: is the more expressed copy the same in different datasets?
    Spearman correlation of log2(TPM_a / TPM_b) between every two datasets."""
    ratio = {}
    for ds, mean in tpm.items():
        a = mean.reindex(pairs.gene_a.values).to_numpy(dtype=float)
        b = mean.reindex(pairs.gene_b.values).to_numpy(dtype=float)
        ok = (a >= min_tpm) & (b >= min_tpm)
        ratio[ds] = np.where(ok, np.log2(np.where(ok, a, 1) / np.where(ok, b, 1)), np.nan)
    names = list(ratio)
    rows = []
    for i, x in enumerate(names):
        for y in names[i + 1:]:
            ok = np.isfinite(ratio[x]) & np.isfinite(ratio[y])
            rows.append({"dataset_a": x, "dataset_b": y, "pairs": int(ok.sum()),
                         "rho_log_ratio": spearman(ratio[x], ratio[y]),
                         "same_dominant_copy": float(np.mean(np.sign(ratio[x][ok]) == np.sign(ratio[y][ok])))})
    return pd.DataFrame(rows)


def matched_random_medians(stat: pd.DataFrame, level: pd.Series, pairs: pd.DataFrame, n_sets: int,
                           rng: np.random.Generator, min_contrasts: int = 12) -> np.ndarray:
    """Median profile correlation of random gene pairs matched to the real pairs on the
    expression decile of both members. ``stat``: genes x contrasts (NaN where unusable)."""
    decile = pd.qcut(level.rank(method="first"), 10, labels=False)
    members = [np.where(decile.to_numpy() == d)[0] for d in range(10)]
    da = decile.reindex(pairs.gene_a.values).to_numpy().astype(int)
    db = decile.reindex(pairs.gene_b.values).to_numpy().astype(int)
    x = stat.to_numpy(dtype=float)
    out = np.empty(n_sets)
    for k in range(n_sets):
        ia, ib = np.empty(len(da), dtype=int), np.empty(len(db), dtype=int)
        for d in range(10):
            ia[da == d] = rng.choice(members[d], size=int((da == d).sum()))
            ib[db == d] = rng.choice(members[d], size=int((db == d).sum()))
        r = profile_correlation(x[ia], x[ib], min_contrasts)
        out[k] = np.nanmedian(r[ia != ib])
    return out


def responses(pairs: pd.DataFrame, de_root: Path, datasets: list[str], theme_pairs: list[dict],
              tpm_root: Path, out_dir: Path, n_perm: int = 10000, n_random: int = 1000,
              seed: int = 20261113, min_mean: float = 20) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    tables = load_contrasts(de_root, datasets)
    names = list(tables)
    sep = pairs[pairs.separable].reset_index(drop=True)
    summary: dict = {"pairs_in_map": int(len(pairs)), "separable_pairs": int(len(sep)),
                     "contrasts": len(names)}

    # positive control: expression dominance
    tpm = {}
    for ds in datasets:
        f = tpm_root / ds / "gene_tpm.tsv.gz"
        if f.exists():
            tpm[ds] = pd.read_csv(f, sep="\t", index_col=0).mean(axis=1)
    dom = expression_dominance(sep, tpm)
    dom.to_csv(out_dir / "expression_dominance.tsv", sep="\t", index=False)
    summary["expression_dominance_rho_median"] = float(dom.rho_log_ratio.median())
    summary["expression_dominance_rho_range"] = [float(dom.rho_log_ratio.min()), float(dom.rho_log_ratio.max())]

    # Q-O1 and Q-O2: profile correlation across the contrasts
    def stacked(p, column):
        cols_a, cols_b = [], []
        for n in names:
            a, b = pair_matrix(p, tables[n], column, min_mean)
            cols_a.append(a)
            cols_b.append(b)
        return np.array(cols_a).T, np.array(cols_b).T

    za, zb = stacked(pairs, "stat")
    r = profile_correlation(za, zb)
    prof = pairs[["gene_a", "gene_b", "identity", "separable"]].copy()
    prof["contrasts_usable"] = (np.isfinite(za) & np.isfinite(zb)).sum(1)
    prof["profile_correlation"] = r
    prof.to_csv(out_dir / "profile_correlation.tsv.gz", sep="\t", index=False)
    use = prof.separable & prof.profile_correlation.notna()
    summary["profile_pairs"] = int(use.sum())
    summary["profile_correlation_median"] = float(prof.profile_correlation[use].median())
    summary["profile_correlation_quartiles"] = [float(x) for x in
                                                 prof.profile_correlation[use].quantile([0.25, 0.75])]
    genes = sorted(set().union(*[set(t.index) for t in tables.values()]))
    stat = pd.DataFrame({n: tables[n].stat.where(tables[n].baseMean >= min_mean).reindex(genes)
                         for n in names})
    level = pd.DataFrame({n: np.log10(tables[n].baseMean.reindex(genes)) for n in names}).mean(axis=1)
    keep = stat.notna().sum(1) >= 12
    stat, level = stat[keep], level[keep]
    real = prof[use & prof.gene_a.isin(stat.index) & prof.gene_b.isin(stat.index)]
    null = matched_random_medians(stat, level, real, n_random, rng)
    summary["random_pairs_median_mean"] = float(null.mean())
    summary["random_pairs_median_max"] = float(null.max())
    summary["random_sets"] = int(n_random)
    summary["random_sets_at_or_above_observed"] = int((null >= summary["profile_correlation_median"]).sum())
    summary["identity_vs_profile_rho"] = spearman(prof.identity[use].to_numpy(),
                                                  prof.profile_correlation[use].to_numpy())
    summary["identity_vs_profile_pairs"] = int(use.sum())

    # Q-O3: reproducibility of copy differences between independent studies
    def compare(p, a, b):
        la_a, la_b = pair_matrix(p, tables[a], "log2FC_mle", min_mean)
        lb_a, lb_b = pair_matrix(p, tables[b], "log2FC_mle", min_mean)
        za_a, za_b = pair_matrix(p, tables[a], "stat", min_mean)
        zb_a, zb_b = pair_matrix(p, tables[b], "stat", min_mean)
        sa_a, sa_b = pair_matrix(p, tables[a], "lfcSE", min_mean)
        sb_a, sb_b = pair_matrix(p, tables[b], "lfcSE", min_mean)
        d1, d2 = la_a - la_b, lb_a - lb_b
        res = swap_test(d1, d2, n_perm, rng)
        res["rho_pair_means"] = spearman((la_a + la_b) / 2, (lb_a + lb_b) / 2)
        strong = (np.abs(za_a + za_b) / np.sqrt(2) >= 3) & (np.abs(zb_a + zb_b) / np.sqrt(2) >= 3)
        res["strong_pairs"] = int(np.nansum(strong & np.isfinite(d1) & np.isfinite(d2)))
        res["rho_strong_pairs"] = spearman(np.where(strong, d1, np.nan), np.where(strong, d2, np.nan))
        z1, z2 = d1 / np.sqrt(sa_a ** 2 + sa_b ** 2), d2 / np.sqrt(sb_a ** 2 + sb_b ** 2)
        ok = np.isfinite(z1) & np.isfinite(z2)
        s1, s2 = ok & (np.abs(z1) >= 2.58), ok & (np.abs(z2) >= 2.58)
        both = s1 & s2
        same = both & (np.sign(z1) == np.sign(z2))
        res.update({"divergent_in_a": int(s1.sum()), "divergent_in_b": int(s2.sum()),
                    "divergent_in_both": int(both.sum()), "same_copy_in_both": int(same.sum()),
                    "expected_same_copy_if_independent": float(s1.sum() * s2.sum() / max(ok.sum(), 1) / 2)})
        return res, z1, z2, same

    def balanced(a, b, max_log2_ratio=1.0):
        """Separable pairs whose copies differ less than two-fold in mean TPM in both datasets
        (added after D-024: a check that unequal expression does not drive the result)."""
        keep = np.ones(len(sep), dtype=bool)
        for name in (a, b):
            mean = tpm[name.split(":")[0]]
            x = mean.reindex(sep.gene_a.values).to_numpy(dtype=float)
            y = mean.reindex(sep.gene_b.values).to_numpy(dtype=float)
            with np.errstate(divide="ignore", invalid="ignore"):
                keep &= np.abs(np.log2(x / y)) < max_log2_ratio
        return sep[keep].reset_index(drop=True)

    rows, listed = [], []
    for tp in theme_pairs:
        for label, p in (("separable", sep), ("all", pairs),
                         ("separable, copies within two-fold in expression", balanced(tp["a"], tp["b"]))):
            res, z1, z2, same = compare(p, tp["a"], tp["b"])
            rows.append({"theme": tp["theme"], "status": tp["status"], "contrast_a": tp["a"],
                         "contrast_b": tp["b"], "pair_set": label, **res})
            if label == "separable":
                hit = p[same][["gene_a", "gene_b", "identity", "product_a", "product_b", "chr_a", "chr_b"]].copy()
                hit.insert(0, "contrast_b", tp["b"])
                hit.insert(0, "contrast_a", tp["a"])
                hit.insert(0, "theme", tp["theme"])
                hit["z_delta_a"], hit["z_delta_b"] = z1[same], z2[same]
                for key, col in (("a", tp["a"]), ("b", tp["b"])):
                    hit[f"log2FC_copy_a_in_{key}"] = tables[col].log2FC_mle.reindex(hit.gene_a.values).values
                    hit[f"log2FC_copy_b_in_{key}"] = tables[col].log2FC_mle.reindex(hit.gene_b.values).values
                listed.append(hit)
    pd.DataFrame(rows).to_csv(out_dir / "copy_specific_reproducibility.tsv", sep="\t", index=False)
    pd.concat(listed).to_csv(out_dir / "replicated_divergent_pairs.tsv", sep="\t", index=False)

    # Context, added after D-024: the same statistic for every pair of contrasts from two studies
    bg = []
    ds_of = {n: n.split(":")[0] for n in names}
    cache = {n: pair_matrix(sep, tables[n], "log2FC_mle", min_mean) for n in names}
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            if ds_of[a] == ds_of[b]:
                continue
            d1 = cache[a][0] - cache[a][1]
            d2 = cache[b][0] - cache[b][1]
            bg.append({"contrast_a": a, "contrast_b": b, "rho_copy_difference": spearman(d1, d2),
                       "rho_pair_means": spearman((cache[a][0] + cache[a][1]) / 2,
                                                  (cache[b][0] + cache[b][1]) / 2),
                       "pairs": int((np.isfinite(d1) & np.isfinite(d2)).sum())})
    bg = pd.DataFrame(bg)
    bg.to_csv(out_dir / "copy_difference_all_contrast_pairs.tsv", sep="\t", index=False)
    summary["background_contrast_pairs"] = int(len(bg))
    summary["background_corr_copy_difference_vs_pair_means"] = float(
        np.corrcoef(bg.rho_copy_difference, bg.rho_pair_means)[0, 1])
    summary["background_slope_copy_difference_on_pair_means"] = float(
        np.polyfit(bg.rho_pair_means, bg.rho_copy_difference, 1)[0])
    summary["background_rho_copy_difference_median"] = float(bg.rho_copy_difference.median())
    summary["background_rho_copy_difference_iqr"] = [float(x) for x in
                                                      bg.rho_copy_difference.quantile([0.25, 0.75])]
    (out_dir / "response_summary.json").write_text(json.dumps(summary, indent=1))
    return summary


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prepare", help="longest proteins of salmon and pike")
    p.add_argument("--salmon-features", type=Path, required=True)
    p.add_argument("--salmon-proteins", type=Path, required=True)
    p.add_argument("--pike-features", type=Path, required=True)
    p.add_argument("--pike-proteins", type=Path, required=True)
    p.add_argument("--out-dir", type=Path, required=True)
    m = sub.add_parser("mcscanx-input", help="gff and blast files for MCScanX")
    m.add_argument("--genes", type=Path, required=True)
    m.add_argument("--self-hits", type=Path, required=True)
    m.add_argument("--prefix", type=Path, required=True)
    q = sub.add_parser("pairs", help="Ss4R pairs from the collinear blocks")
    q.add_argument("--genes", type=Path, required=True)
    q.add_argument("--self-hits", type=Path, required=True)
    q.add_argument("--pike-hits", type=Path, required=True)
    q.add_argument("--collinearity", type=Path, required=True)
    q.add_argument("--out-dir", type=Path, required=True)
    sm = sub.add_parser("simulate", help="reads from one copy of every pair, three designs")
    sm.add_argument("--pairs", type=Path, required=True)
    sm.add_argument("--transcripts", type=Path, required=True, help="one transcript per gene (FASTA)")
    sm.add_argument("--genes", type=Path, required=True, help="one_per_gene.tsv (transcript_id, gene_id)")
    sm.add_argument("--reads-per-gene", type=int, default=200)
    sm.add_argument("--seed", type=int, default=20261113)
    sm.add_argument("--out-dir", type=Path, required=True)
    sp = sub.add_parser("separability", help="cross-assignment of simulated reads between copies")
    sp.add_argument("--pairs", type=Path, required=True)
    sp.add_argument("--tx2gene", type=Path, required=True)
    sp.add_argument("--quant-dir", type=Path, required=True)
    sp.add_argument("--max-cross", type=float, default=0.05)
    sp.add_argument("--out", type=Path, required=True)
    rs = sub.add_parser("responses", help="co-response and reproducibility of copy differences")
    rs.add_argument("--pairs", type=Path, required=True)
    rs.add_argument("--separability", type=Path, required=True)
    rs.add_argument("--synthesis", type=Path, required=True, help="config/synthesis.yaml")
    rs.add_argument("--de-root", type=Path, required=True)
    rs.add_argument("--out-dir", type=Path, required=True)
    rs.add_argument("--permutations", type=int, default=10000)
    rs.add_argument("--random-sets", type=int, default=1000)
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    if args.cmd == "responses":
        import yaml
        cfg = yaml.safe_load(open(args.synthesis))
        pairs = pd.read_csv(args.pairs, sep="\t").merge(
            pd.read_csv(args.separability, sep="\t")[["gene_a", "gene_b", "separable", "max_cross_share"]],
            on=["gene_a", "gene_b"], how="left")
        pairs["separable"] = pairs.separable.fillna(False).astype(bool)
        themes = [{"theme": t["theme"], "status": "pre-specified (D-011)", "a": t["a"], "b": t["b"]}
                  for t in cfg["theme_pairs"]]
        themes += [{"theme": v["theme"], "status": v["variant"], "a": v["a"], "b": v["b"]}
                   for v in cfg["theme_pair_variants"] if str(v["variant"]).startswith("exploratory")]
        summary = responses(pairs, args.de_root, [d["id"] for d in cfg["datasets"]], themes,
                            args.de_root, args.out_dir, args.permutations, args.random_sets)
        log.info("responses: %s", summary)
        return 0
    if args.cmd == "simulate":
        pairs = pd.read_csv(args.pairs, sep="\t")
        one = pd.read_csv(args.genes, sep="\t")
        tx_of = dict(zip(one.gene_id, one.transcript_id))
        wanted = {tx_of[g]: g for g in pd.concat([pairs.gene_a, pairs.gene_b]) if g in tx_of}
        seqs, acc, chunks = {}, None, []
        with open(args.transcripts) as fh:
            for line in fh:
                if line.startswith(">"):
                    if acc in wanted:
                        seqs[wanted[acc]] = "".join(chunks)
                    acc, chunks = line[1:].split()[0], []
                else:
                    chunks.append(line.strip())
        if acc in wanted:
            seqs[wanted[acc]] = "".join(chunks)
        usable = pairs[pairs.gene_a.isin(seqs) & pairs.gene_b.isin(seqs)]
        log.info("%d of %d pairs have both genes in the phase-1 gene table", len(usable), len(pairs))
        args.out_dir.mkdir(parents=True, exist_ok=True)
        rng = np.random.default_rng(args.seed)
        for side in ("a", "b"):
            src = {g: seqs[g] for g in usable[f"gene_{side}"]}
            for design in DESIGNS:
                r1, r2 = simulate_reads(src, design, args.reads_per_gene, rng)
                (args.out_dir / f"{design}.{side}.1.fq").write_text("".join(r1))
                if r2 is not None:
                    (args.out_dir / f"{design}.{side}.2.fq").write_text("".join(r2))
                log.info("%s side %s: %d reads", design, side, len(r1))
        return 0
    if args.cmd == "separability":
        pairs = pd.read_csv(args.pairs, sep="\t")
        t2g = pd.read_csv(args.tx2gene, sep="\t").set_index("transcript_id").gene_id
        out = pairs[["gene_a", "gene_b", "identity"]].copy()
        for design in DESIGNS:
            for side, other in (("a", "b"), ("b", "a")):
                c = cross_assignment(args.quant_dir / f"{design}.{side}" / "quant.sf", t2g,
                                     pairs[f"gene_{side}"], pairs[f"gene_{other}"])
                out[f"{design}_cross_{side}_to_{other}"] = c.cross_share.round(4).values
                out[f"{design}_reads_{side}"] = (c.reads_own + c.reads_partner).round(1).values
        cross = out[[c for c in out.columns if "_cross_" in c]]
        out["max_cross_share"] = cross.max(axis=1)
        out["simulated"] = cross.notna().all(axis=1)
        out["separable"] = out.simulated & (out.max_cross_share <= args.max_cross)
        out.to_csv(args.out, sep="\t", index=False)
        log.info("separable pairs: %d of %d simulated (%d pairs in the map)", int(out.separable.sum()),
                 int(out.simulated.sum()), len(out))
        return 0
    if args.cmd == "prepare":
        args.out_dir.mkdir(parents=True, exist_ok=True)
        s = longest_proteins(args.salmon_features)
        s.to_csv(args.out_dir / "salmon_genes.tsv", sep="\t", index=False)
        n = write_proteins(s, args.salmon_proteins, args.out_dir / "salmon.faa")
        k = longest_proteins(args.pike_features)
        k.to_csv(args.out_dir / "pike_genes.tsv", sep="\t", index=False)
        nk = write_proteins(k, args.pike_proteins, args.out_dir / "pike.faa", prefix="pike|")
        log.info("salmon: %d genes, %d proteins; pike: %d genes, %d proteins", len(s), n, len(k), nk)
    elif args.cmd == "mcscanx-input":
        genes = pd.read_csv(args.genes, sep="\t", dtype={"chromosome": str})
        info = mcscanx_input(genes, read_hits(args.self_hits), args.prefix)
        log.info("MCScanX input: %s", info)
    else:
        args.out_dir.mkdir(parents=True, exist_ok=True)
        genes = pd.read_csv(args.genes, sep="\t", dtype={"chromosome": str})
        pairs = ss4r_pairs(read_collinearity(args.collinearity), read_hits(args.self_hits),
                           read_hits(args.pike_hits), genes)
        blocks = block_table(pairs)
        pairs.to_csv(args.out_dir / "anchor_pairs.tsv.gz", sep="\t", index=False)
        ss = pairs[pairs.ss4r]
        ss.to_csv(args.out_dir / "ss4r_pairs.tsv.gz", sep="\t", index=False)
        blocks.to_csv(args.out_dir / "blocks.tsv", sep="\t", index=False)
        summary = {
            "protein_coding_genes": int(len(genes)),
            "collinear_blocks": int(len(blocks)),
            "anchor_pairs_one_to_one": int(len(pairs)),
            "same_pike_hit": int(pairs.same_pike_hit.sum()),
            "ss4r_pairs": int(len(ss)),
            "ss4r_pairs_also_by_bitscore": int((ss.closer_than_pike_bitscore).sum()),
            "ss4r_identity_quartiles": [float(x) for x in ss.identity.quantile([0.25, 0.5, 0.75])],
            "other_identity_quartiles": [float(x) for x in pairs[~pairs.ss4r].identity.quantile([0.25, 0.5, 0.75])],
            "ss4r_pairs_between_chromosomes": int((ss.chr_a != ss.chr_b).sum()),
            "blocks_called_ss4r": int((blocks.call == "Ss4R").sum()),
        }
        (args.out_dir / "summary.json").write_text(json.dumps(summary, indent=1))
        log.info("pairs: %s", summary)
    return 0


if __name__ == "__main__":
    sys.exit(main())
