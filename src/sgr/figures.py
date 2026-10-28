"""Report figures for the screening stage (each figure has a TSV "table view" twin).

Style follows the project's data-visualisation rules: fixed categorical slot order,
single-hue sequential/ordinal ramps, blue-grey-red diverging, solid hairline grids, text in
ink colours (never the series colour). Palette validated with the dataviz validator
(categorical slots 1-3 and the 4-step ordinal ramp pass in light mode).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.ticker import MaxNLocator  # noqa: E402

SURFACE, INK, INK2, MUTED, GRID, AXIS = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
CAT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
ORD4 = ["#86b6ef", "#3987e5", "#256abf", "#104281"]
SEQ = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
DIVERGING = LinearSegmentedColormap.from_list("bgr", ["#1c5cab", "#86b6ef", "#f0efec", "#ef9a8f", "#c22f2f"])
SEQUENTIAL = LinearSegmentedColormap.from_list("blue", ["#f4f8fd"] + SEQ)


def style() -> None:
    plt.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "font.family": "sans-serif", "font.size": 9, "text.color": INK,
        "axes.labelcolor": INK2, "axes.edgecolor": AXIS, "axes.linewidth": 0.8,
        "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelcolor": INK2, "ytick.labelcolor": INK2,
        "axes.grid": False, "grid.color": GRID, "grid.linewidth": 0.6, "grid.linestyle": "-",
        "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
        "axes.titlesize": 10, "axes.titleweight": "semibold", "axes.titlecolor": INK,
    })


def save(fig, out: Path, table: pd.DataFrame) -> None:
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    table.to_csv(out.with_suffix(".tsv"), sep="\t", index=False)


def funnel(funnel_tsv: Path, out: Path) -> None:
    d = pd.read_csv(funnel_tsv, sep="\t")
    d = d[~d.step.str.contains("excluded")].reset_index(drop=True)
    fig, axes = plt.subplots(1, 2, figsize=(9, 2.6), gridspec_kw={"wspace": 0.55})
    for ax, col, title in zip(axes, ["runs", "bioprojects"], ["Runs", "BioProjects"]):
        y = np.arange(len(d))[::-1]
        ax.barh(y, d[col], height=0.32, color=ORD4[: len(d)])
        for yi, v in zip(y, d[col]):
            ax.text(v * 1.25, yi, f"{v:,}", va="center", color=INK, fontsize=8)
        ax.set_yticks(y, d.step if col == "runs" else [""] * len(d))
        ax.tick_params(axis="y", length=0)
        ax.set_xscale("log")
        ax.set_xlim(1, d[col].max() * 6)
        ax.set_title(title, loc="left")
        ax.xaxis.grid(True)
        ax.set_axisbelow(True)
    fig.suptitle("Discovery funnel: Salmo salar gill RNA-seq in the SRA snapshot of 2026-10-27",
                 x=0.0, ha="left", fontsize=10, fontweight="semibold", y=1.06)
    save(fig, out, d)


def screening_heatmap(scores_tsv: Path, out: Path) -> None:
    s = pd.read_csv(scores_tsv, sep="\t")
    crit = ["C01", "C02", "C03", "C04", "C05", "C06", "C07", "C08", "C09", "C10", "C11"]
    maxima = {"C02": 3, "C05": 3}
    names = ["sample type", "geography", "condition", "stage", "sample size", "replication",
             "sequencing", "publication", "metadata", "compatibility", "location contrast"]
    order = {"C1_within_study_location": 0, "C2_within_study_de": 1, "C3_qualitative": 2, "X_excluded": 3}
    s = s.assign(_o=s["class"].map(order)).sort_values(["_o", "total_score"], ascending=[True, False])
    m = np.array([[r[c] / maxima.get(c, 2) for c in crit] for _, r in s.iterrows()])
    fig, ax = plt.subplots(figsize=(7.2, 0.22 * len(s) + 1.6))
    ax.imshow(m, aspect="auto", cmap=SEQUENTIAL, vmin=0, vmax=1, interpolation="nearest")
    ax.set_xticks(range(len(crit)), [f"{c}\n{n}" for c, n in zip(crit, names)], rotation=90, fontsize=7)
    labels = [f"{r.label} ({r.bioproject})" if r.label != r.bioproject else r.bioproject for _, r in s.iterrows()]
    ax.set_yticks(range(len(s)), labels, fontsize=7)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    # class separators and labels on the right
    cls = s["class"].tolist()
    short = {"C1_within_study_location": "C1 location/environment contrast", "C2_within_study_de": "C2 within-study DE",
             "C3_qualitative": "C3 qualitative only", "X_excluded": "X excluded"}
    start = 0
    for i in range(1, len(cls) + 1):
        if i == len(cls) or cls[i] != cls[start]:
            if i < len(cls):
                ax.axhline(i - 0.5, color=SURFACE, linewidth=3)
            ax.text(len(crit) - 0.3, (start + i - 1) / 2, short[cls[start]], ha="left", va="center",
                    fontsize=7.5, color=INK2, transform=ax.transData, clip_on=False)
            start = i
    for i, (_, r) in enumerate(s.iterrows()):
        ax.text(len(crit) + 3.9, i, f"{r.total_score}", ha="right", va="center", fontsize=7, color=INK, clip_on=False)
    ax.text(len(crit) + 3.9, -1.2, "total /24", ha="right", va="center", fontsize=7, color=MUTED, clip_on=False)
    ax.set_title("Screening scores (fraction of each criterion's maximum; darker = better)", loc="left", pad=14)
    # Colour scale sits under the criterion labels, clear of the data rows.
    cb = fig.colorbar(plt.cm.ScalarMappable(cmap=SEQUENTIAL), ax=ax, orientation="horizontal",
                      fraction=0.012, pad=0.13, aspect=30, anchor=(0.0, 1.0), panchor=(0.0, 0.0))
    cb.set_ticks([0, 0.5, 1], labels=["0", "half", "maximum"])
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=7, length=0)
    save(fig, out, s.drop(columns="_o"))


def geography(catalogue_tsv: Path, scores_tsv: Path, out: Path) -> None:
    c = pd.read_csv(catalogue_tsv, sep="\t").merge(
        pd.read_csv(scores_tsv, sep="\t")[["bioproject", "C02"]], on="bioproject")
    levels = {0: "no evidence", 1: "repository country field", 2: "country stated in text", 3: "named site/stock"}
    tab = pd.crosstab(c.region, c.C02).reindex(columns=[0, 1, 2, 3], fill_value=0)
    tab = tab.loc[tab.sum(axis=1).sort_values().index]
    fig, ax = plt.subplots(figsize=(7.2, 3.0))
    left = np.zeros(len(tab))
    y = np.arange(len(tab))
    for k, col in zip([0, 1, 2, 3], ["#e1e0d9"] + ORD4[1:]):
        vals = tab[k].to_numpy()
        ax.barh(y, vals, left=left, height=0.55, color=col, edgecolor=SURFACE, linewidth=2, label=levels[k])
        left += vals
    for yi, tot in zip(y, left):
        ax.text(tot + 0.2, yi, f"{int(tot)}", va="center", fontsize=8, color=INK)
    ax.set_yticks(y, tab.index)
    ax.set_xlabel("gill RNA-seq BioProjects")
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.xaxis.grid(True)
    ax.set_axisbelow(True)
    ax.legend(loc="lower right", fontsize=7.5, title="strength of geographic evidence (C02)", title_fontsize=7.5)
    ax.set_title("Where do the fish come from? Region by evidence level (38 BioProjects)", loc="left")
    save(fig, out, tab.reset_index())


def coverage(catalogue_tsv: Path, scores_tsv: Path, out: Path) -> None:
    c = pd.read_csv(catalogue_tsv, sep="\t").merge(
        pd.read_csv(scores_tsv, sep="\t")[["bioproject", "analysed"]], on="bioproject")
    c = c[c["class"].isin(["C1_within_study_location", "C2_within_study_de"])].copy()
    # Themes are curated per dataset (config/dataset_curation.yaml), not inferred from text.
    regions = ["Norway", "Scotland", "Ireland", "Canada", "USA", "Chile", "Australia", "Unknown"]
    themes = ["amoebic gill disease", "multifactorial / complex gill disease", "infection / immune stimulation",
              "smoltification / seawater", "environment / husbandry"]
    fig, ax = plt.subplots(figsize=(7.4, 3.3))
    for (ti, th) in enumerate(themes):
        for (ri, rg) in enumerate(regions):
            sub = c[(c.theme == th) & (c.region == rg)]
            for k, (_, r) in enumerate(sub.iterrows()):
                off = (k - (len(sub) - 1) / 2) * 0.18
                ax.scatter(ri + off, ti, s=70, color=CAT[0] if r.analysed else CAT[1], edgecolor=SURFACE,
                           linewidth=1.5, zorder=3)
    ax.set_xticks(range(len(regions)), regions)
    ax.set_yticks(range(len(themes)), themes)
    ax.set_xlim(-0.6, len(regions) - 0.4)
    ax.set_ylim(len(themes) - 0.5, -0.5)
    ax.grid(True)
    ax.set_axisbelow(True)
    ax.scatter([], [], s=50, color=CAT[0], label="reprocessed in this project")
    ax.scatter([], [], s=50, color=CAT[1], label="eligible, not reprocessed")
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=7.5)
    ax.set_title("Eligible datasets (classes C1/C2) by region and biological theme", loc="left")
    save(fig, out, c[["bioproject", "dataset_label", "region", "region_confidence", "theme", "class", "analysed"]])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--funnel", type=Path, default=Path("data/curated/inventory/discovery_funnel.tsv"))
    ap.add_argument("--scores", type=Path, default=Path("results/tables/screening_scores.tsv"))
    ap.add_argument("--catalogue", type=Path, default=Path("data/curated/dataset_catalogue.tsv"))
    ap.add_argument("--outdir", type=Path, default=Path("results/figures"))
    args = ap.parse_args(argv)
    style()
    funnel(args.funnel, args.outdir / "fig1_discovery_funnel.png")
    screening_heatmap(args.scores, args.outdir / "fig2_screening_scores.png")
    geography(args.catalogue, args.scores, args.outdir / "fig3_geographic_evidence.png")
    coverage(args.catalogue, args.scores, args.outdir / "fig4_region_by_theme.png")
    return 0


if __name__ == "__main__":
    sys.exit(main())
