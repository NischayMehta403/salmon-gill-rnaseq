"""Variance components of gill expression and the power of a designed regional study
(DECISIONS.md D-025).

The "variance ladder": how much expression varies between fish of one group, between tanks,
between farm sites of one region, and between studies. From the site and fish components,
the power of a two-region design with S sites per region and n fish per site, and the
false-positive rate of an analysis that treats fish as the unit of replication.

Expression is log2 counts per million after median-of-ratios size factors, with a prior
count of 0.5. Components are method-of-moments estimates from mean squares.
"""
from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import special, stats

from .lesion_signature import log_cpm

log = logging.getLogger(__name__)

# ---------------------------------------------------------------------------- mean squares


def dummies(frame: pd.DataFrame, factors: list[str]) -> np.ndarray:
    """Design matrix: intercept plus treatment-coded columns of the listed factors."""
    cols = [np.ones(len(frame))]
    for f in factors:
        levels = sorted(frame[f].astype(str).unique())
        for lv in levels[1:]:
            cols.append((frame[f].astype(str) == lv).to_numpy(dtype=float))
    return np.column_stack(cols)


def column_space(x: np.ndarray) -> np.ndarray:
    """Orthonormal basis of the column space of ``x``. A design with nested factors is rank
    deficient; a plain QR would then return extra, arbitrary directions."""
    u, sv, _ = np.linalg.svd(x, full_matrices=False)
    return u[:, sv > sv.max() * 1e-10]


def rss(y: np.ndarray, x: np.ndarray) -> tuple[np.ndarray, int]:
    """Residual sum of squares of every row of ``y`` (genes x samples) on design ``x``, and
    the residual degrees of freedom."""
    q = column_space(x)
    resid = y - (y @ q) @ q.T
    return (resid ** 2).sum(1), y.shape[1] - q.shape[1]


def nested_mean_squares(y: np.ndarray, frame: pd.DataFrame, fixed: list[str], unit: str) -> dict:
    """Mean squares for a random ``unit`` (tank or site) fitted after the ``fixed`` factors.

    Returns the unit and residual mean squares, their degrees of freedom, and ``n0``, the
    coefficient of the unit variance in the expected unit mean square."""
    x0 = dummies(frame, fixed)
    x1 = dummies(frame, fixed + [unit])
    rss0, df0 = rss(y, x0)
    rss1, df_res = rss(y, x1)
    df_unit = df0 - df_res
    # E[SS_unit] = df_unit * s2_e + trace(Z' M0 Z) * s2_unit, with M0 the residual projector
    # of the fixed part and Z the unit indicator matrix.
    z = pd.get_dummies(frame[unit].astype(str)).to_numpy(dtype=float)
    q = column_space(x0)
    mz = z - q @ (q.T @ z)
    n0 = float(np.trace(z.T @ mz) / df_unit)
    return {"ms_unit": (rss0 - rss1) / df_unit, "ms_res": rss1 / df_res, "df_unit": int(df_unit),
            "df_res": int(df_res), "n0": n0}


def component(ms_unit: np.ndarray, ms_res: np.ndarray, n0: float) -> np.ndarray:
    """Method-of-moments variance component; not truncated at zero."""
    return (ms_unit - ms_res) / n0


# ---------------------------------------------------------------------------- moderation


def trigamma_inverse(x: float) -> float:
    """Solve trigamma(y) = x by Newton's method (as in limma)."""
    if x > 1e7:
        return 1 / np.sqrt(x)
    if x < 1e-6:
        return 1 / x
    y = 0.5 + 1 / x
    for _ in range(50):
        tri = special.polygamma(1, y)
        dif = tri * (1 - tri / x) / special.polygamma(2, y)
        y += dif
        if -dif / y < 1e-8:
            break
    return float(y)


def fit_f_dist(ms: np.ndarray, df1: float) -> tuple[float, float]:
    """Scale and prior degrees of freedom of a scaled F distribution fitted to mean squares
    (limma's fitFDist). Returns (s0 squared, d0); d0 is inf when the mean squares vary no
    more than sampling alone explains."""
    x = ms[np.isfinite(ms) & (ms > 0)]
    z = np.log(x)
    e = z - special.digamma(df1 / 2) + np.log(df1 / 2)
    evar = e.var(ddof=1) - special.polygamma(1, df1 / 2)
    if evar > 0:
        d0 = 2 * trigamma_inverse(evar)
        s0 = float(np.exp(e.mean() + special.digamma(d0 / 2) - np.log(d0 / 2)))
        return s0, float(d0)
    return float(np.exp(e.mean())), float("inf")


def squeeze(ms: np.ndarray, df1: float) -> tuple[np.ndarray, float, float]:
    """Posterior mean squares, with the fitted scale and prior degrees of freedom."""
    s0, d0 = fit_f_dist(ms, df1)
    if np.isinf(d0):
        return np.full_like(ms, s0), s0, d0
    return (df1 * ms + d0 * s0) / (df1 + d0), s0, d0


# ---------------------------------------------------------------------------- power


def power_site_means(delta: float, s2_site, s2_fish, sites: int, fish: int, alpha: float = 0.001,
                     bins: int = 4000):
    """Power of the t-test on site means for a difference ``delta`` (log2 units) between two
    regions with ``sites`` sites each and ``fish`` fish per site.

    The statistic is noncentral t with 2 (S - 1) degrees of freedom. Its tail probability is
    integrated over the chi-square distribution of the variance estimate on a grid of
    noncentrality values and interpolated, because scipy's noncentral t returns NaN for
    large noncentrality."""
    df = 2 * (sites - 1)
    se = np.sqrt(2 * (np.asarray(s2_site, dtype=float) + np.asarray(s2_fish, dtype=float) / fish) / sites)
    crit = stats.t.ppf(1 - alpha / 2, df)
    ncp = np.abs(delta) / se
    root_v = np.sqrt(stats.chi2.ppf((np.arange(bins) + 0.5) / bins, df) / df)
    grid = np.linspace(0, max(float(np.max(ncp)), 1.0), 2001)
    upper = stats.norm.cdf(grid[:, None] - crit * root_v[None, :]).mean(1)
    lower = stats.norm.cdf(-grid[:, None] - crit * root_v[None, :]).mean(1)
    out = np.interp(ncp, grid, upper + lower)
    return float(out) if np.ndim(out) == 0 else out


def naive_false_positive_rate(s2_site, s2_fish, sites: int, fish: int, alpha: float = 0.001):
    """False-positive rate of a two-sample test that treats the fish as independent, when the
    regions do not differ. The difference of region means has variance
    2 (s2_site / S + s2_fish / (S n)), but the test assumes 2 s2_pooled / (S n), where the
    pooled within-region variance has expectation s2_fish + s2_site n (S - 1) / (S n - 1)."""
    s2_site, s2_fish = np.asarray(s2_site, dtype=float), np.asarray(s2_fish, dtype=float)
    true = s2_site * fish + s2_fish
    assumed = s2_fish + s2_site * fish * (sites - 1) / (sites * fish - 1)
    ratio = np.sqrt(true / assumed)
    df = 2 * (sites * fish - 1)
    crit = stats.t.ppf(1 - alpha / 2, df)
    return 2 * stats.t.sf(crit / ratio, df)


def naive_fpr_simulated(s2_site: float, s2_fish: float, sites: int, fish: int, alpha: float,
                        n_sim: int, rng: np.random.Generator) -> float:
    """Simulated false-positive rate of the fish-level test (the formula above treats the
    pooled variance as fixed, which understates the rate when sites are few)."""
    return simulate(0.0, s2_site, s2_fish, sites, fish, alpha, n_sim, rng)["naive_test"]


def simulate(delta: float, s2_site: float, s2_fish: float, sites: int, fish: int, alpha: float,
             n_sim: int, rng: np.random.Generator) -> dict:
    """Empirical rejection rates of the site-mean test and of the naive fish-level test."""
    site = rng.normal(0, np.sqrt(s2_site), (n_sim, 2, sites, 1))
    y = site + rng.normal(0, np.sqrt(s2_fish), (n_sim, 2, sites, fish))
    y[:, 1] += delta
    means = y.mean(3)                                           # n_sim x 2 x sites
    t_site = stats.ttest_ind(means[:, 1], means[:, 0], axis=1)
    flat = y.reshape(n_sim, 2, sites * fish)
    t_naive = stats.ttest_ind(flat[:, 1], flat[:, 0], axis=1)
    return {"site_mean_test": float((t_site.pvalue < alpha).mean()),
            "naive_test": float((t_naive.pvalue < alpha).mean())}


# ---------------------------------------------------------------------------- data


def expression(de_root: Path, dataset: str, sheet: pd.DataFrame, min_mean: float = 20) -> pd.DataFrame:
    counts = pd.read_csv(de_root / dataset / "gene_counts.tsv.gz", sep="\t", index_col=0)
    counts = counts[[c for c in counts.columns if c in set(sheet.sample_id)]]
    counts = counts[counts.mean(axis=1) >= min_mean]
    return log_cpm(counts)


def analysed(spec: dict) -> pd.DataFrame:
    sheet = pd.read_csv(spec["sample_sheet"], sep="\t", dtype=str)
    return sheet[~sheet.sample_id.isin(spec.get("exclude_samples") or [])].reset_index(drop=True)


def design_factors(spec: dict) -> list[str]:
    return [t.strip() for t in spec["design"].replace("~", "").split("+")]


def summarise(name: str, dataset: str, values: np.ndarray, df: int | None = None) -> dict:
    v = values[np.isfinite(values)]
    q = np.quantile(v, [0.25, 0.5, 0.75])
    return {"level": name, "dataset": dataset, "genes": int(len(v)), "df_per_gene": df,
            "variance_mean": float(v.mean()), "variance_median": float(q[1]),
            "variance_q25": float(q[0]), "variance_q75": float(q[2]),
            "sd_of_mean_variance": float(np.sqrt(max(v.mean(), 0))),
            "share_negative_estimates": float((v < 0).mean())}


def run(cfg: dict, specs: dict[str, dict], de_root: Path, out_dir: Path, seed: int = 20261113) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    rows, summary = [], {}
    fish_var, baseline_mean, baseline_n = {}, {}, {}

    # fish level: residual variance of every dataset under its own design
    for ds in cfg["datasets"]:
        spec = specs[ds]
        sheet = analysed(spec)
        expr = expression(de_root, ds, sheet)
        frame = sheet.set_index("sample_id").loc[expr.columns]
        r, df = rss(expr.to_numpy(), dummies(frame, design_factors(spec)))
        fish_var[ds] = pd.Series(r / df, index=expr.index)
        rows.append(summarise("fish (residual)", ds, fish_var[ds].to_numpy(), df))
        base = cfg["baseline"][ds]
        keep = frame[base["factor"]].isin([str(x) for x in base["levels"]]).to_numpy()
        baseline_mean[ds] = expr.loc[:, keep].mean(axis=1)
        baseline_n[ds] = int(keep.sum())

    # tank level: tanks nested in rearing origin, fitted after the four groups
    t = cfg["tank"]
    sheet = analysed(specs[t["dataset"]])
    expr = expression(de_root, t["dataset"], sheet)
    frame = sheet.set_index("sample_id").loc[expr.columns].copy()
    frame["unit"] = frame[t["nested_in"]].astype(str) + "_" + frame[t["unit"]].astype(str)
    tank = nested_mean_squares(expr.to_numpy(), frame, t["fixed"], "unit")
    tank_comp = pd.Series(component(tank["ms_unit"], tank["ms_res"], tank["n0"]), index=expr.index)
    rows.append(summarise("tank", t["dataset"], tank_comp.to_numpy(), tank["df_unit"]))
    rows.append(summarise("fish within tank", t["dataset"], tank["ms_res"], tank["df_res"]))

    # site level: farms of one region, fitted after the PGD score
    s = cfg["site"]
    sheet = analysed(specs[s["dataset"]])
    expr_site = expression(de_root, s["dataset"], sheet)
    frame = sheet.set_index("sample_id").loc[expr_site.columns]
    site = nested_mean_squares(expr_site.to_numpy(), frame, s["fixed"], s["unit"])
    site_comp = pd.Series(component(site["ms_unit"], site["ms_res"], site["n0"]), index=expr_site.index)
    rows.append(summarise("site", s["dataset"], site_comp.to_numpy(), site["df_unit"]))
    rows.append(summarise("fish within site", s["dataset"], site["ms_res"], site["df_res"]))
    ratio = site_comp / pd.Series(site["ms_res"], index=expr_site.index)
    summary["site"] = {"n0": site["n0"], "df_site": site["df_unit"], "genes": int(len(site_comp)),
                       "median_site_variance": float(site_comp.median()),
                       "median_fish_variance": float(np.median(site["ms_res"])),
                       "median_ratio_site_to_fish": float(ratio.median()),
                       "mean_site_variance": float(site_comp.mean()),
                       "mean_fish_variance": float(site["ms_res"].mean()),
                       "share_genes_site_at_least_fish": float((ratio >= 1).mean())}
    # H-P1: for the median gene, site variance >= fish variance
    summary["H_P1_median_gene_site_at_least_fish"] = bool(site_comp.median() >= np.median(site["ms_res"]))
    summary["tank"] = {"n0": tank["n0"], "df_tank": tank["df_unit"], "genes": int(len(tank_comp)),
                       "median_tank_variance": float(tank_comp.median()),
                       "mean_tank_variance": float(tank_comp.mean()),
                       "median_fish_variance": float(np.median(tank["ms_res"])),
                       "mean_fish_variance": float(tank["ms_res"].mean())}

    # study level: variance of baseline-group means between studies
    for label, members in (("study, eight datasets", cfg["datasets"]),
                           ("study, without the 3'-end dataset",
                            [d for d in cfg["datasets"] if d != cfg["three_prime_dataset"]])):
        means = pd.DataFrame({d: baseline_mean[d] for d in members}).dropna()
        sampling = pd.DataFrame({d: fish_var[d].reindex(means.index) / baseline_n[d] for d in members}).mean(axis=1)
        comp = means.var(axis=1, ddof=1) - sampling
        rows.append(summarise(label, f"{len(members)} datasets", comp.to_numpy(), len(members) - 1))
        if "without" in label:
            study_comp = comp
    ladder = pd.DataFrame(rows)
    ladder.to_csv(out_dir / "ladder.tsv", sep="\t", index=False)

    genes = pd.DataFrame({"site_variance": site_comp, "fish_variance_within_site": pd.Series(site["ms_res"], index=expr_site.index),
                          "tank_variance": tank_comp, "study_variance": study_comp})
    genes.index.name = "gene_id"
    genes.round(5).to_csv(out_dir / "components_by_gene.tsv.gz", sep="\t")

    # power: moderated site and residual mean squares, then components truncated at zero
    ms_site, s0_site, d0_site = squeeze(site["ms_unit"], site["df_unit"])
    ms_res, s0_res, d0_res = squeeze(site["ms_res"], site["df_res"])
    s2_site = np.maximum((ms_site - ms_res) / site["n0"], 0)
    s2_fish = ms_res
    summary["moderation"] = {"site_ms_prior_df": d0_site, "site_ms_prior_scale": s0_site,
                             "residual_ms_prior_df": d0_res, "residual_ms_prior_scale": s0_res,
                             "moderated_site_variance_median": float(np.median(s2_site)),
                             "moderated_site_variance_mean": float(s2_site.mean()),
                             "moderated_share_zero": float((s2_site == 0).mean())}
    p = cfg["power"]
    typical = (float(site_comp.mean()), float(site["ms_res"].mean()))
    grid = []
    for fold in p["folds"]:
        delta = float(np.log2(fold))
        for n in p["fish_per_site"]:
            for S in p["sites_per_region"]:
                pw = power_site_means(delta, s2_site, s2_fish, S, n, p["alpha"])
                grid.append({"fold": fold, "fish_per_site": n, "sites_per_region": S,
                             "share_genes_power_80": float((pw >= 0.8).mean()),
                             "median_power": float(np.median(pw)),
                             "power_typical_gene": float(power_site_means(delta, typical[0], typical[1], S, n, p["alpha"])),
                             "naive_fpr_typical_gene_formula": float(naive_false_positive_rate(typical[0], typical[1], S, n, p["alpha"])),
                             "naive_fpr_typical_gene_simulated": naive_fpr_simulated(
                                 typical[0], typical[1], S, n, p["alpha"], p["simulations"], rng) if fold == p["folds"][0] else np.nan,
                             "naive_fpr_median_over_genes": float(np.median(
                                 naive_false_positive_rate(s2_site, s2_fish, S, n, p["alpha"])))})
    grid = pd.DataFrame(grid)
    # the false-positive rate does not depend on the fold: fill it from the first fold
    key = ["fish_per_site", "sites_per_region"]
    fpr = grid.dropna(subset=["naive_fpr_typical_gene_simulated"]).set_index(key).naive_fpr_typical_gene_simulated
    grid["naive_fpr_typical_gene_simulated"] = [fpr[(n, S)] for n, S in zip(grid.fish_per_site, grid.sites_per_region)]
    grid.to_csv(out_dir / "power.tsv", sep="\t", index=False)
    two = grid[grid.fold == 2]
    summary["typical_gene"] = {"site_variance": typical[0], "fish_variance": typical[1]}
    summary["H_P2_share_genes_power_80_at_3_sites_2fold"] = {
        str(int(n)): float(two[(two.sites_per_region == 3) & (two.fish_per_site == n)].share_genes_power_80.iloc[0])
        for n in p["fish_per_site"]}
    summary["H_P2_holds"] = bool(all(v < 0.5 for v in summary["H_P2_share_genes_power_80_at_3_sites_2fold"].values()))
    need = {}
    for n in p["fish_per_site"]:
        ok = two[(two.fish_per_site == n) & (two.share_genes_power_80 >= 0.5)]
        need[str(int(n))] = int(ok.sites_per_region.min()) if len(ok) else None
    summary["sites_needed_for_half_the_genes_2fold"] = need

    # simulation check of the two formulas
    checks = []
    for S, n, fold in p["simulation_cells"]:
        delta = float(np.log2(fold))
        for d, kind in ((0.0, "no difference"), (delta, f"{fold}-fold difference")):
            sim = simulate(d, typical[0], typical[1], S, n, p["alpha"], p["simulations"], rng)
            checks.append({"sites_per_region": S, "fish_per_site": n, "scenario": kind,
                           "site_mean_test_simulated": sim["site_mean_test"],
                           "site_mean_test_formula": float(power_site_means(d, typical[0], typical[1], S, n, p["alpha"])) if d else p["alpha"],
                           "naive_test_simulated": sim["naive_test"],
                           "naive_test_formula": float(naive_false_positive_rate(typical[0], typical[1], S, n, p["alpha"])) if not d else np.nan})
    pd.DataFrame(checks).to_csv(out_dir / "simulation_check.tsv", sep="\t", index=False)
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=1))
    return summary


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--config", type=Path, default=Path("config/variance_ladder.yaml"))
    ap.add_argument("--de-root", type=Path, default=Path("results/de"))
    ap.add_argument("--out-dir", type=Path, default=Path("results/variance"))
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    cfg = yaml.safe_load(open(args.config))
    specs = {d: yaml.safe_load(open(f"config/analyses/{d}.yaml")) for d in cfg["datasets"]}
    log.info("variance ladder: %s", run(cfg, specs, args.de_root, args.out_dir))
    return 0


if __name__ == "__main__":
    sys.exit(main())
