"""Figures 11-14: the phase-2 analyses (DECISIONS.md D-023 to D-026).

Each figure is written with the table it shows, like figures 1-10. A figure whose inputs are
missing is skipped, so the script can run before every analysis has finished.

Usage: python -m sgr.phase2_figures [--results results] [--out results/figures]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import yaml  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

from sgr.figures import AXIS, CAT, GRID, INK, INK2, MUTED, save, style  # noqa: E402

NEUTRAL = "#c3c2b7"
THEME_SHORT = {"amoebic gill disease": "AGD: Ireland vs Australia",
               "multifactorial / complex gill disease": "Gill damage: Scotland vs Chile",
               "seawater exposure of smolts": "Seawater: USA vs Norway"}


def _short(synth: dict) -> dict[str, str]:
    return {d["id"]: d["short"].split("\n")[0] for d in synth["datasets"]}


def ohnologues(results: Path, synth: dict, out: Path) -> None:
    """Figure 11. (a) The two copies of an Ss4R pair respond alike. (b) Where two studies
    agree on the response of a pair, they also agree on which copy responds more."""
    d = results / "ohnologues"
    prof = pd.read_csv(d / "profile_correlation.tsv.gz", sep="\t")
    prof = prof[prof.separable & prof.profile_correlation.notna()]
    summ = json.loads((d / "response_summary.json").read_text())
    bg = pd.read_csv(d / "copy_difference_all_contrast_pairs.tsv", sep="\t")
    rep = pd.read_csv(d / "copy_specific_reproducibility.tsv", sep="\t")
    rep = rep[rep.pair_set == "separable"]

    fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4.3), gridspec_kw={"width_ratios": [1, 1.15]})
    a.hist(prof.profile_correlation, bins=np.linspace(-1, 1, 41), color=CAT[0], edgecolor="white", linewidth=0.5)
    a.axvline(summ["profile_correlation_median"], color=INK, lw=1.2)
    a.axvline(summ["random_pairs_median_mean"], color=MUTED, lw=1.2, ls=(0, (4, 3)))
    top = a.get_ylim()[1]
    a.text(summ["profile_correlation_median"] - 0.03, top * 0.97, f"Ss4R pairs\nmedian {summ['profile_correlation_median']:.2f}",
           ha="right", va="top", color=INK, fontsize=8)
    a.text(summ["random_pairs_median_mean"] - 0.03, top * 0.72, "random pairs\nmedian "
           f"{summ['random_pairs_median_mean']:.2f}", ha="right", va="top", color=INK2, fontsize=8)
    a.set_xlabel("Correlation of the two copies' Wald statistics across 24 contrasts")
    a.set_ylabel("Ss4R pairs")
    a.set_title(f"a  Copies respond alike ({len(prof):,} separable pairs)", loc="left")

    b.axhline(0, color=AXIS, lw=0.8)
    b.axvline(0, color=AXIS, lw=0.8)
    b.scatter(bg.rho_pair_means, bg.rho_copy_difference, s=14, color=NEUTRAL, edgecolor="white", linewidth=0.4)
    slope, icpt = np.polyfit(bg.rho_pair_means, bg.rho_copy_difference, 1)
    xs = np.array([bg.rho_pair_means.min(), bg.rho_pair_means.max()])
    b.plot(xs, icpt + slope * xs, color=MUTED, lw=1)
    handles = []
    for i, (_, r) in enumerate(rep[rep.status.str.startswith("pre-specified")].iterrows()):
        m = bg[(bg.contrast_a == r.contrast_a) & (bg.contrast_b == r.contrast_b)]
        b.scatter(m.rho_pair_means, m.rho_copy_difference, s=70, color=CAT[i], edgecolor="white", linewidth=1.2, zorder=3)
        handles.append(Line2D([], [], marker="o", ls="", color=CAT[i], markersize=7,
                              label=f"{THEME_SHORT[r.theme]} (ρ = {r.rho:+.2f})"))
    handles.append(Line2D([], [], marker="o", ls="", color=NEUTRAL, markersize=5, label="other pairs of contrasts"))
    b.legend(handles=handles, loc="upper left", fontsize=7.5, handletextpad=0.3)
    b.set_xlabel("Agreement on the response of the pair (Spearman ρ of pair means)")
    b.set_ylabel("Agreement on the copy difference (Spearman ρ)")
    b.set_title(f"b  Copy differences replicate where responses do ({len(bg)} study pairs)", loc="left")
    b.grid(color=GRID)
    fig.tight_layout()
    table = bg.assign(theme=bg.apply(lambda r: next((t for t, a_, b_ in zip(rep.theme, rep.contrast_a, rep.contrast_b)
                                                     if {a_, b_} == {r.contrast_a, r.contrast_b}), ""), axis=1))
    save(fig, out / "fig11_ohnologue_responses.png", table)


def lesion(results: Path, out: Path) -> None:
    """Figure 12. Share of lesion-signature genes that move in the expected direction."""
    r = pd.read_csv(results / "lesion_signature" / "replication.tsv", sep="\t")
    order = {"replication": 0, "none": 1, "negative control": 2}
    r = r.assign(_o=r.prediction.map(order)).sort_values(["_o", "share_expected_sign"], ascending=[True, False])
    colour = {"replication": CAT[0], "none": CAT[1], "negative control": NEUTRAL}
    label = {"replication": "replication predicted", "none": "no prediction", "negative control": "negative control"}
    fig, ax = plt.subplots(figsize=(8.6, 5.2))
    y = np.arange(len(r))[::-1]
    ax.axvline(0.5, color=AXIS, lw=1)
    ax.hlines(y, 0.5, r.share_expected_sign, color=[colour[p] for p in r.prediction], lw=2)
    ax.scatter(r.share_expected_sign, y, s=60, color=[colour[p] for p in r.prediction], edgecolor="white",
               linewidth=1, zorder=3)
    for yi, (_, row) in zip(y, r.iterrows()):
        side = 1 if row.share_expected_sign >= 0.5 else -1
        ax.text(row.share_expected_sign + side * 0.012, yi, f"{row.share_expected_sign:.0%}", va="center",
                ha="left" if side > 0 else "right", fontsize=8, color=INK2)
    ax.set_yticks(y)
    ax.set_yticklabels(r.label, fontsize=8)
    ax.set_xlim(0.2, 0.95)
    ax.set_xlabel("Signature genes with the expected sign (0.5 = no relation)")
    ax.set_title("Lesion signature (Australia, lesion vs distal tissue) in other contrasts", loc="left")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=colour[k], markersize=7, label=label[k]) for k in order],
              loc="lower right", fontsize=8)
    ax.grid(axis="x", color=GRID)
    fig.tight_layout()
    save(fig, out / "fig12_lesion_signature.png",
         r[["label", "prediction", "outcome", "NES_up", "NES_down", "share_expected_sign",
            "significant_expected_sign", "significant_opposite_sign", "rho_wald_all_genes"]])


def variance(results: Path, out: Path) -> None:
    """Figure 13. (a) Variance ladder. (b) Power of a two-region design. (c) False positives
    of a fish-level test."""
    d = results / "variance"
    ladder = pd.read_csv(d / "ladder.tsv", sep="\t")
    power = pd.read_csv(d / "power.tsv", sep="\t")
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(12.5, 4.1), gridspec_kw={"width_ratios": [1.15, 1, 0.8]})

    rows = [("tank", "PRJNA852873", "Tank\n6 tanks"),
            ("site", "E-MTAB-8855", "Farm site\n3 sites"),
            ("fish (residual)", None, "Fish\n8 datasets"),
            ("study, without the 3'-end dataset", None, "Study\n7 datasets")]
    vals = []
    for level, ds, lab in rows:
        m = ladder[ladder.level == level]
        if ds:
            m = m[m.dataset == ds]
        vals.append({"level": lab.replace("\n", " "), "mean_variance": m.variance_mean.mean(),
                     "lowest": m.variance_mean.min(), "highest": m.variance_mean.max()})
    t = pd.DataFrame(vals)
    x = np.arange(len(t))
    a.bar(x, t.mean_variance, width=0.55, color=[CAT[2], CAT[2], NEUTRAL, CAT[1]], edgecolor="white")
    a.vlines(x[2], t.lowest[2], t.highest[2], color=INK2, lw=1.2)
    for xi, v, hi in zip(x, t.mean_variance, t.highest):
        a.text(xi, max(v, hi) + 0.008, f"{v:.3f}", ha="center", fontsize=8, color=INK2)
    a.set_xticks(x)
    a.set_xticklabels([r[2] for r in rows], fontsize=8)
    a.set_ylabel("Mean variance of log2 CPM across genes")
    a.set_title("a  Variance ladder", loc="left")

    two = power[power.fold == 2]
    for i, n in enumerate(sorted(two.fish_per_site.unique())):
        m = two[two.fish_per_site == n]
        b.plot(m.sites_per_region, m.share_genes_power_80, marker="o", ms=4, lw=1.8, color=CAT[i],
               label=f"{int(n)} fish per site")
    b.axhline(0.5, color=AXIS, lw=0.8, ls=(0, (4, 3)))
    b.set_xlabel("Sites per region")
    b.set_ylabel("Genes with at least 80% power")
    b.set_ylim(0, 1)
    b.set_xticks(range(2, 13, 2))
    b.legend(fontsize=8, loc="lower right")
    b.set_title("b  Two-fold regional difference, α = 0.001", loc="left")
    b.grid(color=GRID)

    fpr = two.groupby("fish_per_site").naive_fpr_typical_gene_simulated.mean()
    c.bar(np.arange(len(fpr)), fpr.values, width=0.55, color=CAT[7], edgecolor="white")
    c.axhline(0.001, color=INK, lw=1)
    c.annotate("nominal\n0.001", xy=(1, 0.001), xycoords=("axes fraction", "data"), xytext=(4, 0),
               textcoords="offset points", va="center", fontsize=8, color=INK2)
    for xi, v in enumerate(fpr.values):
        c.text(xi, v, f"{v:.3f}", ha="center", va="bottom", fontsize=8, color=INK2)
    c.set_xticks(np.arange(len(fpr)))
    c.set_xticklabels([f"{int(n)}" for n in fpr.index])
    c.set_xlabel("Fish per site")
    c.set_ylabel("False-positive rate")
    c.set_title("c  Fish treated as replicates", loc="left")
    fig.tight_layout()
    save(fig, out / "fig13_variance_and_power.png",
         two[["sites_per_region", "fish_per_site", "share_genes_power_80", "power_typical_gene",
              "naive_fpr_typical_gene_simulated"]])


def genotypes(results: Path, synth: dict, out: Path) -> None:
    """Figure 14. (a) Genotype PCA. (b) Ancestry index by dataset. (c) Sample identity:
    kinship against genotype discordance for every pair of runs within a dataset. (d) Fst
    between the fish of each pair of datasets (exploratory)."""
    from sgr.figures import SEQUENTIAL
    d = results / "genotype"
    runs = pd.read_csv(d / "runs.tsv", sep="\t")
    summ = json.loads((d / "summary.json").read_text())
    short = {**_short(synth), "PRJNA552604": "Scotland AGD"}
    names = {"E-MTAB-8855": "Scotland PGD", "PRJNA852873": "Scotland RAS/loch",
             "PRJNA816922": "USA (Maine)", "PRJNA1116796": "Canada (N. Scotia)", "GSE166760": "Australia (Tas.)"}
    order = list(dict.fromkeys(runs.dataset))
    colour = {ds: CAT[i % len(CAT)] for i, ds in enumerate(order)}
    marker = {ds: ["o", "s", "^"][i // len(CAT)] for i, ds in enumerate(order)}
    lab = {ds: names.get(ds, short.get(ds, ds)) for ds in order}

    fig, ((a, b), (c, e)) = plt.subplots(2, 2, figsize=(12.5, 9.6))
    for ds in order:
        m = runs[runs.dataset == ds]
        a.scatter(m.PC1, m.PC2, s=22, color=colour[ds], marker=marker[ds], edgecolor="white", linewidth=0.5,
                  label=lab[ds])
    evr = summ["pca_explained_variance"]
    a.set_xlabel(f"PC1 ({evr[0]:.0%} of variance)")
    a.set_ylabel(f"PC2 ({evr[1]:.0%})")
    a.legend(fontsize=7.5, loc="upper center", ncol=3, handletextpad=0.2, columnspacing=0.8)
    a.set_ylim(a.get_ylim()[0], a.get_ylim()[1] + 0.35 * (a.get_ylim()[1] - a.get_ylim()[0]))
    a.text(0.02, 0.02, "North American lineage", transform=a.transAxes, fontsize=8, color=INK2)
    a.text(0.98, 0.02, "European lineage", transform=a.transAxes, fontsize=8, color=INK2, ha="right")
    a.set_title(f"a  Genotypes at {summ['sites_passing_filters']:,} sites (pre-registered filter)", loc="left")

    pos = {ds: i for i, ds in enumerate(order[::-1])}
    rng = np.random.default_rng(0)
    for ds in order:
        m = runs[runs.dataset == ds]
        b.scatter(m.ancestry_index, pos[ds] + rng.uniform(-0.18, 0.18, len(m)), s=14, color=colour[ds],
                  marker=marker[ds], edgecolor="white", linewidth=0.4)
    for v in (0.25, 0.75):
        b.axvline(v, color=AXIS, lw=0.8, ls=(0, (4, 3)))
    b.set_yticks(list(pos.values()))
    b.set_yticklabels([lab[ds] for ds in pos], fontsize=8)
    b.set_xlim(-0.03, 1.03)
    b.set_xlabel("Share of North American-type alleles at diagnostic sites")
    b.set_title(f"b  Ancestry index ({summ['diagnostic_sites']} diagnostic sites)", loc="left")

    pairs = pd.read_csv(d / "sensitivity_kinship_within_dataset.tsv.gz", sep="\t")
    flagged = pd.read_csv(d / "flagged_pairs.tsv", sep="\t")
    sens = flagged[flagged.relation_sensitivity == "same individual"]
    lab_pairs = pairs[pairs.labelled_same_fish]
    other = pairs[~pairs.labelled_same_fish]
    c.scatter(other.kinship, other.discordance, s=5, color=NEUTRAL, linewidth=0, label="other pairs")
    c.scatter(lab_pairs.kinship, lab_pairs.discordance, s=16, color=CAT[0], edgecolor="white", linewidth=0.4,
              label="labelled as one fish (positive controls)")
    groups = [("GSE179972", lambda f: f.sample_a.str.startswith("d04") & f.sample_b.str.startswith("d07"),
               "Ireland: liver-profile run = 4 dpi fish", CAT[1]),
              ("GSE179972", lambda f: f.sample_a.str.startswith("d00"), "Ireland: two 0 dpi controls", CAT[3]),
              ("PRJNA1244153", lambda f: f.dataset == "PRJNA1244153", "Chile: damaged + non-damaged", CAT[2]),
              ("PRJNA552604", lambda f: f.dataset == "PRJNA552604", "Scotland AGD: F468 and F558", CAT[6]),
              ("E-MTAB-8276", lambda f: f.dataset == "E-MTAB-8276", "Norway: close relatives", CAT[4])]
    for ds, rule, text, col in groups:
        m = sens[(sens.dataset == ds) & rule(sens)]
        c.scatter(m.kinship_sensitivity, m.discordance_sensitivity, s=34, color=col, marker="D",
                  edgecolor=INK, linewidth=0.5, label=f"{text} ({len(m)})", zorder=3)
    c.axvline(0.354, color=INK, lw=0.9, ls=(0, (4, 3)))
    c.text(0.36, 0.995, "same\nindividual", transform=c.get_xaxis_transform(), fontsize=7.5, color=INK2,
           va="top")
    c.set_xlabel("KING-robust kinship")
    c.set_ylabel("Genotype discordance")
    c.legend(fontsize=7, loc="lower left", frameon=True, framealpha=0.95, edgecolor="none")
    c.set_title("c  Sample identity within datasets (dataset-specific sites)", loc="left")

    fst = pd.read_csv(d / "exploratory_fst.tsv", sep="\t")
    ids = order
    mat = pd.DataFrame(np.nan, index=ids, columns=ids)
    for r in fst.itertuples():
        mat.loc[r.dataset_a, r.dataset_b] = mat.loc[r.dataset_b, r.dataset_a] = r.fst
    lin = runs.groupby("dataset", sort=False).ancestry_index.median()
    ids = sorted(ids, key=lambda x: (-lin[x], x))
    mat = mat.loc[ids, ids]
    im = e.imshow(mat.to_numpy(dtype=float), cmap=SEQUENTIAL, vmin=0, vmax=0.6)
    for i in range(len(ids)):
        for j in range(len(ids)):
            v = mat.iat[i, j]
            if np.isfinite(v):
                e.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=7,
                       color="white" if v > 0.35 else INK)
    e.set_xticks(range(len(ids)))
    e.set_xticklabels([lab[x] for x in ids], rotation=40, ha="right", fontsize=7.5)
    e.set_yticks(range(len(ids)))
    e.set_yticklabels([lab[x] for x in ids], fontsize=7.5)
    e.grid(False)
    cb = fig.colorbar(im, ax=e, fraction=0.045, pad=0.02)
    cb.set_label("Hudson's Fst", fontsize=8)
    e.set_title("d  Genetic distance between studies (exploratory)", loc="left")
    fig.tight_layout()
    save(fig, out / "fig14_genotypes.png",
         runs[["dataset", "sample_id", "run", "sites_called", "PC1", "PC2", "ancestry_index",
               "ancestry_index_sensitivity", "mito_clade", "genetic_individual"]])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--results", type=Path, default=Path("results"))
    ap.add_argument("--synthesis", type=Path, default=Path("config/synthesis.yaml"))
    ap.add_argument("--out", type=Path, default=Path("results/figures"))
    args = ap.parse_args(argv)
    style()
    synth = yaml.safe_load(open(args.synthesis))
    jobs = [("ohnologues/response_summary.json", lambda: ohnologues(args.results, synth, args.out)),
            ("lesion_signature/replication.tsv", lambda: lesion(args.results, args.out)),
            ("variance/power.tsv", lambda: variance(args.results, args.out)),
            ("genotype/summary.json", lambda: genotypes(args.results, synth, args.out))]
    for needed, job in jobs:
        if (args.results / needed).exists():
            job()
        else:
            print(f"skipped: {needed} not found")
    return 0


if __name__ == "__main__":
    sys.exit(main())
