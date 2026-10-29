"""Figures for the reprocessed datasets and the cross-study synthesis.

Every figure has a TSV twin with the plotted values (same name, .tsv). Style and palette
follow src/sgr/figures.py. A scatter uses at most three categorical colours. A fourth
level is encoded by marker shape, and comparisons of many datasets are drawn as small
multiples. Figures whose inputs do not exist yet are skipped, with a message.

Usage: python -m sgr.result_figures [--results results] [--synthesis config/synthesis.yaml]
"""
from __future__ import annotations

import argparse
import sys
import textwrap
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import yaml  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from scipy.cluster.hierarchy import leaves_list, linkage  # noqa: E402

from sgr.figures import AXIS, CAT, DIVERGING, GRID, INK, INK2, MUTED, SEQ, SURFACE, save, style  # noqa: E402

UP, DOWN = "#c22f2f", "#1c5cab"   # diverging poles (DIVERGING ends): up-regulated / down-regulated
NEUTRAL = "#c3c2b7"
MARKERS = ["o", "^", "s"]

# Within-study PCA encodings: colour = main factor (<= 3 levels, or an ordinal ramp),
# shape = secondary factor (<= 3 levels).
PCA_ENCODING = {
    "E-MTAB-8855": {"colour": "site", "shape": "pgd"},
    "PRJNA1244153": {"colour": "group"},
    "GSE179972": {"colour": "dpi", "ordinal": True},
    "GSE166760": {"colour": "group"},
    "PRJNA816922": {"colour": "salinity", "shape": "stress"},
    "E-MTAB-8276": {"colour": "salinity", "shape": "day"},
    "PRJNA852873": {"colour": "rearing", "shape": "stim"},
    "PRJNA1116796": {"colour": "salinity"},
}


def _datasets(synth: dict) -> list[dict]:
    return synth["datasets"]


def _ordinal(n: int) -> list[str]:
    idx = np.linspace(1, len(SEQ) - 1, n).round().astype(int)
    return [SEQ[i] for i in idx]


def qc_overview(results: Path, synth: dict, out: Path) -> None:
    rows = []
    for d in _datasets(synth):
        f = results / "qc" / d["id"] / "qc_summary.tsv"
        if f.exists():
            rows.append(pd.read_csv(f, sep="\t").assign(dataset=d["id"], label=d["label"]))
    if not rows:
        print("skip QC overview: no qc_summary.tsv yet")
        return
    q = pd.concat(rows, ignore_index=True)
    tissue = [pd.read_csv(f, sep="\t")[["run", "log2_liver_to_gill", "flag_tissue_identity"]]
              for d in _datasets(synth) if (f := results / "qc" / d["id"] / "tissue_identity.tsv").exists()]
    if tissue:
        q = q.merge(pd.concat(tissue, ignore_index=True), on="run", how="left")
    labels = [d["label"] for d in _datasets(synth) if d["id"] in set(q.dataset)]
    ypos = {lab: i for i, lab in enumerate(labels)}
    rng = np.random.default_rng(1)
    q["_y"] = q.label.map(ypos) + rng.uniform(-0.18, 0.18, len(q))
    q["_flag"] = q.filter(like="flag_").fillna(False).astype(bool).any(axis=1)
    panels = [("salmon_percent_mapped", "reads mapped by Salmon (%)"),
              ("reads_after_filter", "reads after fastp (millions)")]
    if tissue:
        panels.append(("log2_liver_to_gill", "liver / gill marker panels (log2 TPM ratio)"))
    fig, axes = plt.subplots(1, len(panels), figsize=(4.8 * len(panels), 0.55 * len(labels) + 1.4), sharey=True,
                             gridspec_kw={"wspace": 0.08})
    for ax, (col, xlab) in zip(axes, panels):
        x = q[col] / (1e6 if col == "reads_after_filter" else 1)
        ok = ~q._flag
        ax.scatter(x[ok], q._y[ok], s=26, color=CAT[0], edgecolor=SURFACE, linewidth=1, zorder=3,
                   label="passes all QC flags")
        ax.scatter(x[~ok], q._y[~ok], s=34, color=CAT[1], marker="D", edgecolor=SURFACE, linewidth=1,
                   zorder=4, label="flagged (see table)")
        ax.set_xlabel(xlab)
        ax.xaxis.grid(True)
        ax.set_axisbelow(True)
        ax.tick_params(axis="y", length=0)
    axes[0].axvline(50, color=MUTED, linewidth=1)
    axes[0].text(51, -0.42, "flag < 50%", fontsize=7, color=INK2, va="top")
    if tissue:
        axes[2].axvline(0, color=MUTED, linewidth=1)
        axes[2].text(0.5, -0.42, "liver = gill", fontsize=7, color=INK2, va="top")
    axes[0].set_yticks(range(len(labels)), labels)
    axes[0].set_ylim(len(labels) - 0.5, -0.5)
    axes[1].legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), fontsize=7.5, ncol=2)
    axes[0].set_title("Read QC, quantification and tissue identity per run (first 6 M spots per run)"
                      if tissue else "Read QC and quantification per run (first 6 M spots per run)", loc="left", pad=22)
    save(fig, out, q.drop(columns=["_y"]))


def pca_panels(results: Path, synth: dict, out: Path) -> None:
    ds = [d for d in _datasets(synth) if (results / "de" / d["id"] / "pca_vst_top2000.tsv").exists()]
    if not ds:
        print("skip within-study PCA: no PCA tables yet")
        return
    ncol = 4 if len(ds) > 4 else len(ds)
    nrow = int(np.ceil(len(ds) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.0 * ncol, 2.9 * nrow), squeeze=False,
                             gridspec_kw={"hspace": 0.9, "wspace": 0.38})
    twins = []
    for ax, d in zip(axes.flat, ds):
        p = pd.read_csv(results / "de" / d["id"] / "pca_vst_top2000.tsv", sep="\t")
        ve = pd.read_csv(results / "de" / d["id"] / "pca_variance.tsv", sep="\t").set_index("pc").percent_variance
        enc = PCA_ENCODING.get(d["id"], {})
        ccol, scol = enc.get("colour"), enc.get("shape")
        clev = sorted(p[ccol].astype(str).unique()) if ccol else ["all"]
        cmap = dict(zip(clev, _ordinal(len(clev)) if enc.get("ordinal") else CAT[: len(clev)]))
        slev = sorted(p[scol].astype(str).unique()) if scol else ["all"]
        smap = dict(zip(slev, MARKERS))
        for cl in clev:
            for sl in slev:
                m = np.ones(len(p), bool)
                if ccol:
                    m &= p[ccol].astype(str).eq(cl).to_numpy()
                if scol:
                    m &= p[scol].astype(str).eq(sl).to_numpy()
                ax.scatter(p.PC1[m], p.PC2[m], s=30, color=cmap[cl], marker=smap[sl], edgecolor=SURFACE,
                           linewidth=1, zorder=3)
        ax.set_xlabel(f"PC1 ({ve.get('PC1', float('nan')):.0f}%)")
        ax.set_ylabel(f"PC2 ({ve.get('PC2', float('nan')):.0f}%)")
        ax.set_title(textwrap.fill(d["label"], 34), loc="left", fontsize=8)
        ax.grid(True)
        ax.set_axisbelow(True)
        ax.tick_params(labelsize=7)
        handles = [Line2D([], [], marker="o", linestyle="", color=cmap[c], markersize=5, label=c) for c in clev
                   if ccol]
        handles += [Line2D([], [], marker=smap[s], linestyle="", color=MUTED, markersize=5, label=s) for s in slev
                     if scol]
        if handles:
            ax.legend(handles=handles, fontsize=6.5, loc="upper left", bbox_to_anchor=(0.0, -0.28),
                      ncol=min(len(handles), 5), handletextpad=0.2, columnspacing=0.8)
        twins.append(p.assign(dataset=d["id"]))
    for ax in list(axes.flat)[len(ds):]:
        ax.set_visible(False)
    # Reserve a fixed band (in inches) above the panel titles for the figure title.
    height = fig.get_figheight()
    fig.subplots_adjust(top=1 - 0.85 / height)
    fig.suptitle("Within-study PCA (VST, 2,000 most variable genes)", x=0.06, ha="left",
                 fontsize=10, fontweight="semibold", y=1 - 0.12 / height)
    save(fig, out, pd.concat(twins, ignore_index=True))


def de_counts(results: Path, synth: dict, out: Path) -> None:
    rows = []
    for d in _datasets(synth):
        f = results / "de" / d["id"] / "de_summary.tsv"
        if f.exists():
            rows.append(pd.read_csv(f, sep="\t").assign(dataset=d["id"], label=d["label"]))
    if not rows:
        print("skip DE counts: no de_summary.tsv yet")
        return
    s = pd.concat(rows, ignore_index=True)
    fig, ax = plt.subplots(figsize=(8.4, 0.26 * len(s) + 0.42 * s.dataset.nunique() + 1.0))
    y, ticks, labels, heads = 0.0, [], [], []
    ypos = []
    for lab, sub in s.groupby("label", sort=False):
        heads.append((y, lab))
        y += 0.9
        for _, r in sub.iterrows():
            ypos.append(y)
            ticks.append(y)
            labels.append(f"{r.numerator} vs {r.denominator}".replace("_", " ")
                          + f" (n {r.n_numerator} v {r.n_denominator})")
            y += 1.0
        y += 0.5
    s["_y"] = ypos
    lim = max(s.up.max(), s.down.max()) * 1.25 + 1
    ax.barh(s._y, s.up, height=0.55, color=UP, label="up-regulated")
    ax.barh(s._y, -s.down, height=0.55, color=DOWN, label="down-regulated")
    for _, r in s.iterrows():
        ax.text(r.up + lim * 0.015, r._y, f"{r.up:,}", va="center", fontsize=7, color=INK)
        ax.text(-r.down - lim * 0.015, r._y, f"{r.down:,}", va="center", ha="right", fontsize=7, color=INK)
    for yh, lab in heads:
        ax.text(-lim, yh, lab, fontsize=8, fontweight="semibold", color=INK, va="center")
    ax.axvline(0, color=AXIS, linewidth=1)
    ax.set_yticks(ticks, labels, fontsize=7.5)
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(y, -0.6)
    ax.set_xlim(-lim, lim)
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{abs(int(v)):,}"))
    ax.set_xlabel("genes at padj < 0.05 (DESeq2 Wald test, BH)")
    ax.xaxis.grid(True)
    ax.set_axisbelow(True)
    ax.legend(loc="lower right", fontsize=7.5)
    ax.set_title("Differentially expressed genes per within-study contrast", loc="left")
    save(fig, out, s.drop(columns=["_y"]))


def _load_hallmark(results: Path, synth: dict) -> pd.DataFrame:
    f = results / "synthesis" / "hallmark_fgsea_all_contrasts.tsv"
    if not f.exists():
        return pd.DataFrame()
    fg = pd.read_csv(f, sep="\t")
    order = {d["id"]: i for i, d in enumerate(_datasets(synth))}
    fg["_o"] = fg.dataset.map(order)
    return fg


def _contrast_order(results: Path, synth: dict, fg: pd.DataFrame) -> list[str]:
    """Contrasts grouped by dataset (synthesis order), in each dataset's spec order."""
    present = set(fg.contrast_id)
    cols = []
    for d in _datasets(synth):
        f = results / "de" / d["id"] / "de_summary.tsv"
        spec_order = pd.read_csv(f, sep="\t").contrast.tolist() if f.exists() else []
        mine = sorted(c for c in present if c.split(":")[0] == d["id"])
        cols += [f"{d['id']}:{c}" for c in spec_order if f"{d['id']}:{c}" in present]
        cols += [c for c in mine if c not in cols]
    return cols


def nes_heatmap(results: Path, synth: dict, out: Path) -> None:
    fg = _load_hallmark(results, synth)
    if fg.empty:
        print("skip NES heatmap: run cross_study_synthesis.py first")
        return
    cols = _contrast_order(results, synth, fg)
    nes = fg.pivot_table(index="pathway", columns="contrast_id", values="NES").reindex(columns=cols)
    padj = fg.pivot_table(index="pathway", columns="contrast_id", values="padj").reindex(columns=cols)
    filled = nes.fillna(0)
    order = leaves_list(linkage(filled.to_numpy(), "average", metric="euclidean")) if len(filled) > 2 else range(len(filled))
    nes, padj = nes.iloc[order], padj.iloc[order]
    lim = 3.0
    fig, ax = plt.subplots(figsize=(0.32 * len(cols) + 3.6, 0.17 * len(nes) + 2.4))
    ax.imshow(nes.clip(-lim, lim).to_numpy(), aspect="auto", cmap=DIVERGING, vmin=-lim, vmax=lim,
              interpolation="nearest")
    yy, xx = np.where((padj < synth.get("alpha", 0.05)).to_numpy())
    ax.scatter(xx, yy, s=5, color=INK, marker="o", linewidth=0, zorder=3)
    ax.set_yticks(range(len(nes)), [p.replace("_", " ").lower() for p in nes.index], fontsize=6)
    ax.set_xticks(range(len(cols)), [c.split(":")[1].replace("_vs_", " vs ").replace("_", " ") for c in cols],
                  rotation=90, fontsize=6.5)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ds = [c.split(":")[0] for c in cols]
    short = {d["id"]: d.get("short", d["id"]) for d in _datasets(synth)}
    start = 0
    for i in range(1, len(ds) + 1):
        if i == len(ds) or ds[i] != ds[start]:
            if i < len(ds):
                ax.axvline(i - 0.5, color=SURFACE, linewidth=3)
            ax.text((start + i - 1) / 2, -0.9, short.get(ds[start], ds[start]), ha="center", va="bottom",
                    fontsize=6.5, color=INK2, linespacing=1.1)
            start = i
    cb = fig.colorbar(plt.cm.ScalarMappable(cmap=DIVERGING, norm=plt.Normalize(-lim, lim)), ax=ax,
                      fraction=0.025, pad=0.02)
    cb.set_label("NES (clipped at ±3)", fontsize=7)
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=6.5, length=0)
    ax.set_title("Hallmark pathways across within-study contrasts (dot: padj < 0.05)", loc="left", pad=30)
    twin = nes.reset_index().melt(id_vars="pathway", var_name="contrast_id", value_name="NES").merge(
        padj.reset_index().melt(id_vars="pathway", var_name="contrast_id", value_name="padj"))
    save(fig, out, twin)


def _label_points(ax, pts: pd.DataFrame) -> None:
    """Label a few points without overlap. A label sits on the side of its point away from
    the nearer vertical edge, labels on one side are stacked at least 8% of the y-range
    apart, and each label is joined to its point by a thin line."""
    if pts.empty:
        return
    (x0, x1), (y0, y1) = ax.get_xlim(), ax.get_ylim()
    gap, dx = 0.08 * (y1 - y0), 0.06 * (x1 - x0)
    right = pts.x > (x0 + x1) / 2
    for on_right, sub in pts.groupby(right):
        sub = sub.sort_values("y", ascending=False)
        ty = []
        for y in sub.y:
            ty.append(y if not ty else min(y, ty[-1] - gap))
        # A stack pushed below the axis is moved up as a whole, keeping its spacing.
        lift = max(0.0, (y0 + gap / 2) - ty[-1])
        for (name, r), t in zip(sub.iterrows(), ty):
            ax.annotate(name.replace("_", " ").lower(), (r.x, r.y),
                        xytext=(r.x - dx if on_right else r.x + dx, t + lift), fontsize=6, color=INK2,
                        va="center", ha="right" if on_right else "left",
                        arrowprops={"arrowstyle": "-", "color": MUTED, "linewidth": 0.6})


def theme_pair_panels(results: Path, synth: dict, out: Path) -> None:
    fg = _load_hallmark(results, synth)
    tp_f = results / "synthesis" / "theme_pairs.tsv"
    if fg.empty or not tp_f.exists():
        print("skip theme pairs: run cross_study_synthesis.py first")
        return
    tp = pd.read_csv(tp_f, sep="\t")
    tp = tp[tp.pathways_compared.notna()] if "pathways_compared" in tp else tp.iloc[0:0]
    if tp.empty:
        print("skip theme pairs: no pair has results in both contrasts yet")
        return
    nes = fg.pivot_table(index="pathway", columns="contrast_id", values="NES")
    padj = fg.pivot_table(index="pathway", columns="contrast_id", values="padj")
    alpha = synth.get("alpha", 0.05)
    fig, axes = plt.subplots(1, len(tp), figsize=(3.8 * len(tp), 3.7), squeeze=False,
                             gridspec_kw={"wspace": 0.42})
    twins = []
    for ax, (_, r) in zip(axes.flat, tp.iterrows()):
        a, b = r.contrast_a, r.contrast_b
        d = pd.DataFrame({"nes_a": nes[a], "nes_b": nes[b], "padj_a": padj[a], "padj_b": padj[b]}).dropna(
            subset=["nes_a", "nes_b"])
        both = (d.padj_a < alpha) & (d.padj_b < alpha)
        same = both & (np.sign(d.nes_a) == np.sign(d.nes_b))
        opp = both & ~same
        ax.axhline(0, color=AXIS, linewidth=1)
        ax.axvline(0, color=AXIS, linewidth=1)
        ax.scatter(d.nes_a[~both], d.nes_b[~both], s=22, color=NEUTRAL, edgecolor=SURFACE, linewidth=1,
                   zorder=2, label="not significant in both")
        ax.scatter(d.nes_a[same], d.nes_b[same], s=30, color=CAT[0], edgecolor=SURFACE, linewidth=1, zorder=3,
                   label="significant in both, same direction")
        ax.scatter(d.nes_a[opp], d.nes_b[opp], s=30, color=CAT[1], marker="D", edgecolor=SURFACE, linewidth=1,
                   zorder=3, label="significant in both, opposite")
        top = d[both].assign(m=lambda x: x.nes_a.abs() + x.nes_b.abs()).nlargest(4, "m")
        _label_points(ax, top.rename(columns={"nes_a": "x", "nes_b": "y"}))
        ax.set_xlabel(f"NES, {a.replace(':', ' ').replace('_vs_', ' vs ').replace('_', ' ')}", fontsize=7.5)
        ax.set_ylabel(f"NES, {b.replace(':', ' ').replace('_vs_', ' vs ').replace('_', ' ')}", fontsize=7.5)
        rank = (f"\nrank {int(r.cross_study_pairs_rho_ge)} of {int(r.cross_study_pairs)} cross-study pairs"
                if "cross_study_pairs" in r and pd.notna(r.cross_study_pairs_rho_ge) else "")
        ax.set_title(f"{r.theme}\nSpearman rho = {r.spearman_rho_nes:.2f} ({int(r.pathways_compared)} pathways){rank}",
                     loc="left", fontsize=8.5)
        ax.grid(True)
        ax.set_axisbelow(True)
        twins.append(d.reset_index().assign(theme=r.theme, contrast_a=a, contrast_b=b))
    axes.flat[0].legend(loc="upper left", bbox_to_anchor=(0.0, -0.2), fontsize=7, ncol=3)
    fig.suptitle("Pre-specified cross-region theme pairs: Hallmark NES (descriptive; D-011)", x=0.0, ha="left",
                 fontsize=10, fontweight="semibold", y=1.06)
    save(fig, out, pd.concat(twins, ignore_index=True))


def study_vs_condition(results: Path, synth: dict, out: Path) -> None:
    vf, sf = results / "synthesis" / "merged_pca_variance_partition.tsv", results / "synthesis" / "merged_pca_samples.tsv"
    if not (vf.exists() and sf.exists()):
        print("skip study-vs-condition: merged PCA not computed yet")
        return
    v = pd.read_csv(vf, sep="\t")
    p = pd.read_csv(sf, sep="\t")
    ds = [d for d in _datasets(synth) if d["id"] in set(p.dataset)]
    fig = plt.figure(figsize=(11.5, 4.8))
    ncol = int(np.ceil(len(ds) / 2))
    gs = fig.add_gridspec(2, 1 + ncol, width_ratios=[1.9] + [1] * ncol, hspace=0.6, wspace=0.3)
    ax = fig.add_subplot(gs[:, 0])
    resid = 1 - v.r2_study - v.r2_condition_within_study_added
    y = np.arange(len(v))
    ax.barh(y, v.r2_study, height=0.55, color=CAT[0], edgecolor=SURFACE, linewidth=2, label="study")
    ax.barh(y, v.r2_condition_within_study_added, left=v.r2_study, height=0.55, color=CAT[2], edgecolor=SURFACE,
            linewidth=2, label="condition within study")
    ax.barh(y, resid, left=v.r2_study + v.r2_condition_within_study_added, height=0.55, color=GRID,
            edgecolor=SURFACE, linewidth=2, label="residual")
    ax.set_yticks(y, [f"{r.pc} ({r.percent_variance:.0f}% var.)" for _, r in v.iterrows()], fontsize=7.5)
    ax.set_ylim(len(v) - 0.5, -0.5)
    ax.set_xlim(0, 1)
    ax.set_xlabel("share of the component's variance")
    ax.tick_params(axis="y", length=0)
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, -0.13), fontsize=7, ncol=3)
    ax.set_title("Share of each merged PC explained by\nstudy, and by condition within study", loc="left", fontsize=8.5)
    for i, d in enumerate(ds):
        a2 = fig.add_subplot(gs[i // ncol, 1 + i % ncol])
        m = p.dataset.eq(d["id"])
        a2.scatter(p.PC1[~m], p.PC2[~m], s=6, color=GRID, linewidth=0, zorder=2)
        a2.scatter(p.PC1[m], p.PC2[m], s=10, color=CAT[0], linewidth=0, zorder=3)
        a2.set_title(d.get("short", d["label"].split(" (")[0]), loc="left", fontsize=6.5)
        a2.set_xticks([])
        a2.set_yticks([])
        for sp in a2.spines.values():
            sp.set_color(GRID)
    fig.suptitle(f"Merged log-CPM PCA on {int(v.genes_shared.iloc[0]):,} shared genes "
                 "(small panels: PC1 vs PC2, one dataset highlighted)", x=0.0, ha="left", fontsize=10,
                 fontweight="semibold", y=1.02)
    save(fig, out, v)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--results", type=Path, default=Path("results"))
    ap.add_argument("--synthesis", type=Path, default=Path("config/synthesis.yaml"))
    ap.add_argument("--outdir", type=Path, default=Path("results/figures"))
    args = ap.parse_args(argv)
    style()
    synth = yaml.safe_load(open(args.synthesis))
    qc_overview(args.results, synth, args.outdir / "fig5_qc_per_sample.png")
    pca_panels(args.results, synth, args.outdir / "fig6_pca_within_study.png")
    de_counts(args.results, synth, args.outdir / "fig7_de_counts.png")
    nes_heatmap(args.results, synth, args.outdir / "fig8_hallmark_nes_heatmap.png")
    theme_pair_panels(args.results, synth, args.outdir / "fig9_theme_pairs.png")
    study_vs_condition(args.results, synth, args.outdir / "fig10_study_vs_condition.png")
    return 0


if __name__ == "__main__":
    sys.exit(main())
