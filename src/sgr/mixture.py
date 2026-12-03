"""Is one library the same fish as another, a mixture of two fish, or a different fish?
(DECISIONS.md D-029)

For an ordered pair X -> Y: at sites where X is homozygous, count the reads of Y that carry
the allele X lacks. If Y is X, only sequencing errors carry it. If Y mixes X's RNA with a share
alpha of another fish's, it appears at alpha/2 or alpha. If Y is a different fish, it appears
at 0.5 or close to 1. A five-component binomial mixture is fitted by maximum likelihood:

    p in {e, alpha/2 + e, alpha + e, 0.5, 1 - e},  0 <= e <= 0.02,  0 <= alpha <= 0.35.

The weights of the two second-fish components are fixed at the rates seen in two different
fish of the same dataset (``calibrate``), so that alpha is identifiable (D-029, deviations).
The weights of the different-fish components are free (EM on a grid of alpha and e). The 95%
interval of alpha is the profile-likelihood interval. Thresholds are those fixed in D-029.
"""
from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import gammaln

from sgr import genotype

log = logging.getLogger(__name__)
ALPHA_GRID = np.round(np.arange(0, 0.35001, 0.005), 4)
ERROR_GRID = np.round(np.arange(0.0005, 0.02001, 0.0005), 4)


def informative(ref_x, alt_x, ref_y, alt_y, keep, min_depth: int = 20, hom_max: float = 0.02):
    """Sites where both runs have depth >= min_depth and X is homozygous; returns (k, n): the
    reads of Y that carry the allele X lacks, and Y's depth."""
    dx, dy = ref_x + alt_x, ref_y + alt_y
    ok = keep & (dx >= min_depth) & (dy >= min_depth)
    with np.errstate(divide="ignore", invalid="ignore"):
        fx = np.where(dx > 0, alt_x / np.maximum(dx, 1), np.nan)
    hom_ref = ok & (fx <= hom_max)
    hom_alt = ok & (fx >= 1 - hom_max)
    k = np.concatenate([alt_y[hom_ref], ref_y[hom_alt]])
    n = np.concatenate([dy[hom_ref], dy[hom_alt]])
    return k.astype(float), n.astype(float)


def _component(coef, k, n, p: float) -> np.ndarray:
    p = min(max(p, 1e-12), 1 - 1e-12)
    return coef + k * np.log(p) + (n - k) * np.log1p(-p)


def em_weights(logp: np.ndarray, w0: np.ndarray | None = None, iters: int = 500,
               tol: float = 1e-7) -> tuple[np.ndarray, float]:
    """Mixture weights by EM for fixed component log-likelihoods (sites x components)."""
    m = logp.shape[1]
    w = np.full(m, 1 / m) if w0 is None else np.maximum(w0, 1e-6) / np.maximum(w0, 1e-6).sum()
    last = -np.inf
    mx = logp.max(1, keepdims=True)
    lik = np.exp(logp - mx)
    base = float(mx.sum())
    for _ in range(iters):
        mix = lik * w
        tot = mix.sum(1)
        ll = base + float(np.log(tot).sum())
        w = (mix / tot[:, None]).mean(0)
        if ll - last < tol:
            break
        last = ll
    return w, ll


def calibrate(k: np.ndarray, n: np.ndarray) -> tuple[float, float]:
    """Rates at which a different fish is heterozygous (h) or homozygous (g) for the other
    allele at X-homozygous sites: weights of the 0.5 and 1 - e components with no second fish."""
    coef = gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)
    best = (-np.inf, None)
    for e in ERROR_GRID:
        w, ll = em_weights(np.column_stack([_component(coef, k, n, q) for q in (e, 0.5, 1 - e)]))
        if ll > best[0]:
            best = (ll, w)
    return float(best[1][1]), float(best[1][2])


def fit(k: np.ndarray, n: np.ndarray, h: float, g: float) -> dict:
    """Maximum-likelihood fit over the alpha and error grids; profile interval for alpha.

    Y is either X's fish, possibly with a share alpha of a second fish Z, or a different
    fish. Z is a fish of the same population, so at X-homozygous sites it is heterozygous at
    rate h and homozygous for the other allele at rate g (from ``calibrate``). Free: the error
    e, alpha, and the weights of the different-fish components (0.5 and 1 - e)."""
    if len(k) == 0:
        return {"sites": 0}
    coef = gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)
    best = {"ll": -np.inf}
    profile = np.full(len(ALPHA_GRID), -np.inf)
    for e in ERROR_GRID:
        c_err, c_half, c_one = (_component(coef, k, n, q) for q in (e, 0.5, 1 - e))
        w = None
        for i, alpha in enumerate(ALPHA_GRID):
            same = np.logaddexp.reduce(np.column_stack([
                np.log(max(1 - h - g, 1e-12)) + c_err,
                np.log(max(h, 1e-12)) + _component(coef, k, n, alpha / 2 + e),
                np.log(max(g, 1e-12)) + _component(coef, k, n, alpha + e)]), axis=1)
            w, ll = em_weights(np.column_stack([same, c_half, c_one]), w)
            profile[i] = max(profile[i], ll)
            if ll > best["ll"]:
                best = {"ll": ll, "alpha": float(alpha), "error": float(e), "weights": w}
    inside = ALPHA_GRID[2 * (best["ll"] - profile) <= stats.chi2.ppf(0.95, 1)]
    w = best["weights"]
    return {"sites": int(len(k)), "alpha": best["alpha"], "alpha_ci95": [float(inside.min()), float(inside.max())],
            "error": best["error"], "weight_same_fish": float(w[0]), "weight_half": float(w[1]),
            "weight_one": float(w[2]), "foreign_weight": float(w[1] + w[2]), "h": h, "g": g,
            "log_likelihood": float(best["ll"]), "share_reads_above_0.35": float(np.mean(k / n >= 0.35))}


def classify(res: dict) -> str:
    """The decision rules of D-029."""
    if res.get("sites", 0) == 0:
        return "no sites"
    lo, hi = res["alpha_ci95"]
    if res["foreign_weight"] >= 0.05:
        return "different fish"
    if res["foreign_weight"] < 0.02 and hi < 0.03:
        return "same fish, clean"
    if res["foreign_weight"] < 0.02 and lo > 0.03:
        return "same fish with a second fish mixed in"
    return "unresolved"


def analyse(sites_file: Path, sites_table: Path, counts_dir: Path, pairs: list[tuple[str, str, str]],
            calibration: tuple[str, str], out_dir: Path, depths: tuple[int, ...] = (20, 50)) -> pd.DataFrame:
    """``pairs``: (label, run X, run Y); each is tested in both directions. ``calibration``:
    (run X, run Y) of two different fish, which sets the rates h and g. The first depth is the
    one fixed in D-029; the others are a sensitivity analysis added after the results were seen
    (D-031)."""
    sites = pd.read_csv(sites_file, sep="\t", header=None, names=["chrom", "pos", "ref", "alt"])
    keep = (pd.read_csv(sites_table, sep="\t").het_fraction <= 0.7).to_numpy()
    counts = {}

    def load(run):
        if run not in counts:
            counts[run] = genotype.read_site_counts(counts_dir / f"{run}.sites.tsv", sites)
        return counts[run]

    h, g = calibrate(*informative(*load(calibration[0]), *load(calibration[1]), keep))
    log.info("calibration %s -> %s: h = %.3f, g = %.3f", *calibration, h, g)
    rows, fractions = [], []
    for depth in depths:
        for label, x, y in pairs:
            for a, b in ((x, y), (y, x)):
                k, n = informative(*load(a), *load(b), keep, min_depth=depth)
                res = fit(k, n, h, g)
                res.update({"pair": label, "x": a, "y": b, "min_depth": depth, "call": classify(res),
                            "status": "pre-registered (D-029)" if depth == depths[0] else "sensitivity (post hoc)"})
                rows.append(res)
                if depth == depths[0]:
                    fractions.append(pd.DataFrame({"pair": label, "x": a, "y": b, "k": k.astype(int),
                                                   "n": n.astype(int)}))
                log.info("depth %d, %s %s -> %s: %s", depth, label, a, b, res["call"])
    out = pd.DataFrame(rows)
    out_dir.mkdir(parents=True, exist_ok=True)
    pd.concat(fractions).to_csv(out_dir / "informative_sites.tsv.gz", sep="\t", index=False)
    cols = ["status", "min_depth", "pair", "x", "y", "call", "sites", "alpha", "alpha_ci95", "error", "foreign_weight",
            "weight_same_fish", "weight_half", "weight_one", "h", "g", "share_reads_above_0.35",
            "log_likelihood"]
    out[cols].to_csv(out_dir / "mixture_tests.tsv", sep="\t", index=False)
    return out


# ---------------------------------------------------------------------------- the second fish (D-032)


def informative_sites(ref_x, alt_x, ref_y, alt_y, keep, min_depth: int = 20, hom_max: float = 0.02):
    """As ``informative``, but also returns the site indices and whether the allele X lacks is
    the alternative allele (X homozygous for the reference) or the reference allele."""
    dx, dy = ref_x + alt_x, ref_y + alt_y
    ok = keep & (dx >= min_depth) & (dy >= min_depth)
    with np.errstate(divide="ignore", invalid="ignore"):
        fx = np.where(dx > 0, alt_x / np.maximum(dx, 1), np.nan)
    hom_ref, hom_alt = ok & (fx <= hom_max), ok & (fx >= 1 - hom_max)
    idx = np.concatenate([np.where(hom_ref)[0], np.where(hom_alt)[0]])
    other_is_alt = np.concatenate([np.ones(hom_ref.sum(), bool), np.zeros(hom_alt.sum(), bool)])
    k = np.where(other_is_alt, alt_y[idx], ref_y[idx]).astype(float)
    n = dy[idx].astype(float)
    return idx, other_is_alt, k, n


def copies_of_other(ref_z, alt_z, idx, other_is_alt) -> np.ndarray:
    """Genotype of a candidate (D-023 rules) as copies of the allele X lacks; -1 if missing."""
    gz = genotype.call_genotypes(ref_z[idx], alt_z[idx]).astype(int)
    return np.where(gz < 0, -1, np.where(other_is_alt, gz, 2 - gz))


def candidate_fit(k: np.ndarray, n: np.ndarray, g: np.ndarray, alphas=np.round(np.arange(0, 0.5001, 0.005), 4)):
    """Maximum likelihood of k ~ Binomial(n, e + alpha * g / 2) over the alpha and error grids."""
    coef = gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)
    best = (-np.inf, np.nan, np.nan)
    for e in ERROR_GRID:
        p = np.clip(e + alphas[:, None] * g[None, :] / 2, 1e-12, 1 - 1e-12)
        ll = (coef[None, :] + k[None, :] * np.log(p) + (n - k)[None, :] * np.log1p(-p)).sum(1)
        i = int(ll.argmax())
        if ll[i] > best[0]:
            best = (float(ll[i]), float(alphas[i]), float(e))
    return best


def score_candidates(k, n, idx, other_is_alt, candidates: dict[str, tuple[np.ndarray, np.ndarray]],
                     h: float, g2: float) -> pd.DataFrame:
    """LLR of each candidate's genotype model against the population model, on the sites
    where the candidate has a genotype (D-032)."""
    rows = []
    for name, (ref_z, alt_z) in candidates.items():
        g = copies_of_other(ref_z, alt_z, idx, other_is_alt)
        use = g >= 0
        if use.sum() < 50:
            rows.append({"candidate": name, "sites": int(use.sum())})
            continue
        ll_c, alpha, e = candidate_fit(k[use], n[use], g[use].astype(float))
        pop = fit(k[use], n[use], h, g2)
        carries = g[use] > 0
        rows.append({"candidate": name, "sites": int(use.sum()), "sites_carrying": int(carries.sum()),
                     "alpha": alpha, "error": e, "llr": ll_c - pop["log_likelihood"],
                     "llr_per_site": (ll_c - pop["log_likelihood"]) / use.sum(),
                     "carried_alleles_seen": float((k[use][carries] > 0).mean()) if carries.any() else np.nan})
    t = pd.DataFrame(rows).sort_values("llr", ascending=False, na_position="last").reset_index(drop=True)
    t["rank"] = np.arange(1, len(t) + 1)
    return t


def decide(scores: pd.DataFrame, min_llr: float = 20, margin: float = 20,
           alpha_range: tuple[float, float] = (0.15, 0.30)) -> str | None:
    """The decision rule of D-032: the identified candidate, or None."""
    s = scores.dropna(subset=["llr"])
    if s.empty:
        return None
    top = s.iloc[0]
    second = s.iloc[1].llr if len(s) > 1 else -np.inf
    ok = top.llr >= min_llr and top.llr - second >= margin and alpha_range[0] <= top.alpha <= alpha_range[1]
    return str(top.candidate) if ok else None


def synthetic_mixture(k_n_sites, x_counts, z_counts, idx, other_is_alt, share: float,
                      rng: np.random.Generator) -> np.ndarray:
    """Reads of the allele X lacks in a synthetic library of (1 - share) X and share Z, drawn at
    the depths ``n`` of the real library from the two runs' allele fractions."""
    n = k_n_sites
    def frac(counts):
        ref, alt = counts
        d = (ref + alt)[idx].astype(float)
        a = np.where(other_is_alt, alt[idx], ref[idx]).astype(float)
        return np.where(d > 0, a / np.maximum(d, 1), 0.0)
    p = (1 - share) * frac(x_counts) + share * frac(z_counts)
    return rng.binomial(n.astype(int), np.clip(p, 0, 1)).astype(float)


def identify(sites_file: Path, sites_table: Path, x_file: Path, y_file: Path, candidate_files: dict[str, Path],
             positive: tuple[str, Path], negative: Path, out_dir: Path, sheet: Path | None = None,
             share: float = 0.2, seed: int = 20261203) -> dict:
    rng = np.random.default_rng(seed)
    sites = pd.read_csv(sites_file, sep="\t", header=None, names=["chrom", "pos", "ref", "alt"])
    keep = (pd.read_csv(sites_table, sep="\t").het_fraction <= 0.7).to_numpy()
    read = lambda f: genotype.read_site_counts(Path(f), sites)  # noqa: E731
    x, y = read(x_file), read(y_file)
    cands = {name: read(f) for name, f in candidate_files.items()}
    pos_name, pos_file = positive
    pos_counts = read(pos_file)
    neg_counts = read(negative)
    h, g2 = calibrate(*informative(*x, *pos_counts, keep))
    idx, other_is_alt, k, n = informative_sites(*x, *y, keep)
    label = {}
    if sheet is not None:
        sh = pd.read_csv(sheet, sep="\t")
        label = dict(zip(sh.run, sh.sample_id))

    tables, calls = [], {}
    # positive control: the planted fish is scored from a 50% thinning of its counts
    thinned = tuple(rng.binomial(c.astype(int), 0.5) for c in pos_counts)
    k_pos = synthetic_mixture(n, x, pos_counts, idx, other_is_alt, share, rng)
    cands_pos = {**{c: v for c, v in cands.items() if c != pos_name}, pos_name: thinned}
    k_neg = synthetic_mixture(n, x, neg_counts, idx, other_is_alt, share, rng)
    for analysis, kk, cc in (("positive control", k_pos, cands_pos), ("negative control", k_neg, cands),
                             ("F558G", k, cands)):
        t = score_candidates(kk, n, idx, other_is_alt, cc, h, g2)
        t.insert(0, "analysis", analysis)
        t["sample_id"] = t.candidate.map(label)
        calls[analysis] = decide(t)
        t["identified"] = t.candidate == calls[analysis]
        tables.append(t)
    out = pd.concat(tables, ignore_index=True)
    out_dir.mkdir(parents=True, exist_ok=True)
    out.to_csv(out_dir / "source_scores.tsv", sep="\t", index=False)
    controls_pass = calls["positive control"] == pos_name and calls["negative control"] is None
    summary = {"h": h, "g": g2, "informative_sites": int(len(k)), "candidates": len(cands),
               "positive_control_identified": calls["positive control"],
               "negative_control_identified": calls["negative control"],
               "controls_pass": bool(controls_pass),
               "identified": calls["F558G"] if controls_pass else None,
               "identified_sample": label.get(calls["F558G"]) if controls_pass and calls["F558G"] else None}
    (out_dir / "source_summary.json").write_text(json.dumps(summary, indent=1))
    return summary


def main_identify(argv) -> int:
    ap = argparse.ArgumentParser(description="Which fish is mixed into a library? (D-032)")
    ap.add_argument("--sites", type=Path, required=True)
    ap.add_argument("--site-table", type=Path, required=True)
    ap.add_argument("--x", type=Path, required=True, help="allele counts of the main fish")
    ap.add_argument("--y", type=Path, required=True, help="allele counts of the mixed library")
    ap.add_argument("--candidates", nargs="+", required=True, help="RUN=counts file")
    ap.add_argument("--positive-control", type=Path, required=True)
    ap.add_argument("--positive-control-name", required=True)
    ap.add_argument("--negative-control", type=Path, required=True)
    ap.add_argument("--sheet", type=Path)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args(argv)
    summary = identify(args.sites, args.site_table, args.x, args.y,
                       dict(c.split("=", 1) for c in args.candidates),
                       (args.positive_control_name, args.positive_control), args.negative_control,
                       args.out_dir, args.sheet)
    log.info("identify: %s", summary)
    return 0


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if argv and argv[0] == "identify":
        logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
        return main_identify(argv[1:])
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--sites", type=Path, required=True, help="results/genotype/candidate_sites.tsv.gz")
    ap.add_argument("--site-table", type=Path, required=True, help="results/genotype/sites.tsv.gz")
    ap.add_argument("--counts-dir", type=Path, required=True)
    ap.add_argument("--pair", nargs=3, action="append", metavar=("LABEL", "RUN_X", "RUN_Y"), required=True)
    ap.add_argument("--calibration", nargs=2, metavar=("RUN_X", "RUN_Y"), required=True,
                    help="two different fish of the same dataset; sets the rates h and g")
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    out = analyse(args.sites, args.site_table, args.counts_dir, [tuple(p) for p in args.pair],
                  tuple(args.calibration), args.out_dir)
    summary = {f"depth {r.min_depth}, {r.pair}: {r.x} -> {r.y}": f"{r.call} (alpha {r.alpha:.3f})"
               for r in out.itertuples()}
    (args.out_dir / "summary.json").write_text(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
