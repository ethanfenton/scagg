"""
Summarise benchmark results into tables and figures.

    python analyze.py results/    ->  results/summary.md, results/*.png
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ALPHA = 0.05

# display name, family
METHODS = {
    "wilcoxon_sc":        ("Wilcoxon, single cells", "naive"),
    "naive_mc10_rand":    ("voom, metacells 10 (no block)", "naive"),
    "dupcor_sc":          ("limma-trend + dupCor, single cells", "single-cell mixed"),
    "dupcor_mc10_rand":   ("voom + dupCor, metacells 10 random", "metacell mixed"),
    "dupcor_mc20_rand":   ("voom + dupCor, metacells 20 random", "metacell mixed"),
    "dupcor_mc10_sim":    ("voom + dupCor, metacells 10 similarity", "metacell mixed"),
    "dupcor_mc20_sim":    ("voom + dupCor, metacells 20 similarity", "metacell mixed"),
    "dupcor_binned_mc10_rand": ("voom + binned dupCor, metacells 10 random", "metacell mixed"),
    "dupcor_binned_mc10_sim":  ("voom + binned dupCor, metacells 10 similarity", "metacell mixed"),
    "dream_mc10_rand":    ("dream, metacells 10 random", "metacell mixed"),
    "dream_mc10_sim":     ("dream, metacells 10 similarity", "metacell mixed"),
    "edger_pb":           ("edgeR QL, pseudobulk", "pseudobulk"),
    "deseq2_pb":          ("DESeq2, pseudobulk", "pseudobulk"),
    "voom_pb":            ("limma-voom, pseudobulk", "pseudobulk"),
}
# validated categorical slots 1-4 (dataviz reference palette, light mode)
FAMILY_COLOR = {
    "naive": "#ec4647",            # slot 8 red: the anti-pattern
    "single-cell mixed": "#f47230",
    "metacell mixed": "#257de0",
    "pseudobulk": "#00b894",
}
UNIT_LABEL = {
    "sc": "single cells", "mc10_rand": "metacells 10, random",
    "mc20_rand": "metacells 20, random", "mc10_sim": "metacells 10, similarity",
    "mc20_sim": "metacells 20, similarity", "pb": "pseudobulk",
}
TEXT = "#191919"
TEXT2 = "#666666"
GRID = "#e6e6e6"


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1)
    return out


def per_rep_metrics(pv):
    rows = []
    for (scen, rep, m), d in pv.groupby(["scenario", "rep", "method"]):
        p = d["pvalue"].fillna(1).to_numpy()
        q = bh(p)
        sig = q < ALPHA
        truth = d["is_de"].to_numpy()
        # a call counts as true only if the direction matches
        right_sign = np.sign(d["logfc"].to_numpy()) == np.sign(d["true_lfc"].to_numpy())
        tp = sig & truth & right_sign
        rows.append(dict(
            scenario=scen, rep=rep, method=m,
            fpr05=float((p[~truth] < 0.05).mean()),
            fpr01=float((p[~truth] < 0.01).mean()),
            n_sig=int(sig.sum()),
            any_fd=bool((sig & ~truth).any()),
            tpr=float(tp.sum() / max(truth.sum(), 1)),
            fdr=float((sig.sum() - tp.sum()) / max(sig.sum(), 1)),
        ))
    return pd.DataFrame(rows)


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=TEXT2, labelcolor=TEXT)
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.set_axisbelow(True)


def dot_panel(ax, met, col, order, ref=None, xlabel="", log=False):
    g = met.groupby("method")[col]
    y = np.arange(len(order))[::-1]
    for yi, m in zip(y, order):
        v = g.get_group(m)
        c = FAMILY_COLOR[METHODS[m][1]]
        lo, hi = np.percentile(v, [10, 90])
        ax.plot([lo, hi], [yi, yi], color=c, lw=2, solid_capstyle="round", alpha=0.45)
        ax.scatter([v.mean()], [yi], s=60, color=c, edgecolor="white", lw=2, zorder=3)
    if ref is not None:
        ax.axvline(ref, color=TEXT2, lw=1, ls="--", zorder=1)
    ax.set_yticks(y, [METHODS[m][0] for m in order])
    ax.set_xlabel(xlabel, color=TEXT)
    if log:
        ax.set_xscale("log")
    style(ax)


def legend(fig):
    from matplotlib.lines import Line2D
    labels = {"naive": "cells or metacells as independent replicates (naive)",
              "single-cell mixed": "single cells + sample block",
              "metacell mixed": "scagg metacells + sample block",
              "pseudobulk": "pseudobulk (one value per sample)"}
    h = [Line2D([], [], marker="o", ls="", color=FAMILY_COLOR[k], markersize=8,
                label=v) for k, v in labels.items()]
    fig.legend(handles=h, loc="lower center", ncol=2, frameon=False, fontsize=9,
               labelcolor=TEXT)


def main(res_dir):
    res = Path(res_dir)
    # pandas reads the scenario name "null" as missing; put it back
    pv = pd.read_csv(res / "pvalues.csv.gz", low_memory=False).fillna({"scenario": "null"})
    var = pd.read_csv(res / "variance.csv").fillna({"scenario": "null"})
    met = per_rep_metrics(pv)
    met.to_csv(res / "metrics_per_rep.csv", index=False)
    order = [m for m in METHODS if m in set(met["method"])]

    # ── tables ──
    null = met[met.scenario == "null"]
    de = met[met.scenario == "de"]
    tab_null = null.groupby("method").agg(
        fpr_p05=("fpr05", "mean"), fpr_p01=("fpr01", "mean"),
        mean_false_hits_bh05=("n_sig", "mean"), reps_with_any_false_hit=("any_fd", "mean"))
    tab_de = de.groupby("method").agg(power_bh05=("tpr", "mean"), fdr_bh05=("fdr", "mean"))
    tab = tab_null.join(tab_de)
    eq = met[met.scenario == "null_eqvar"]
    if len(eq):
        tab = tab.join(eq.groupby("method").agg(fpr_p05_equal_donor_var=("fpr05", "mean")))
    tab = tab.loc[order]
    tab.index = [METHODS[m][0] for m in tab.index]

    vs = var[var.scenario == "null"].groupby("units").agg(
        units_per_sample=("units_per_sample", "median"),
        within_var=("within_var", "mean"), between_var=("between_var", "mean"),
        icc=("icc", "mean"), dupcor_consensus=("dupcor", "mean"))
    vs = vs.loc[[u for u in UNIT_LABEL if u in vs.index]]
    vs.index = [UNIT_LABEL[u] for u in vs.index]

    t = pd.read_csv(res / "timing.csv")
    with open(res / "summary.md", "w") as f:
        f.write(f"Replicates: {null.rep.nunique()} null, {de.rep.nunique()} DE, "
                f"{eq.rep.nunique()} null with equal donor variance across genes. "
                f"Genes tested per replicate: median {int(t.n_genes_tested.median())}.\n\n")
        f.write("## Variance by unit type (null scenario, median over genes, mean over reps)\n\n")
        f.write(vs.to_markdown(floatfmt=".3f") + "\n\n")
        f.write("## Calibration (null) and power / FDR (10% DE genes), BH 0.05\n\n")
        f.write(tab.to_markdown(floatfmt=".3f") + "\n\n")
        tcols = [c for c in t.columns if c not in ("scenario", "rep", "n_cells", "n_genes_tested")]
        f.write("## Median runtime per replicate (s)\n\n")
        f.write(t[tcols].median().to_frame("seconds").to_markdown(floatfmt=".1f") + "\n")
    print((res / "summary.md").read_text())

    plt.rcParams.update({"font.size": 10, "font.family": "DejaVu Sans"})

    # ── figure 1: variance ──
    v = var[(var.scenario == "null") & (var.units != "pb")]
    units = [u for u in UNIT_LABEL if u in set(v.units)]
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.6), sharey=True)
    y = np.arange(len(units))[::-1]
    for ax, col, title in zip(axes, ["within_var", "between_var", "icc"],
                              ["Within-sample variance", "Between-sample variance",
                               "Within-sample correlation (ICC)"]):
        g = v.groupby("units")[col]
        means = [g.get_group(u).mean() for u in units]
        ax.barh(y, means, height=0.6, color="#257de0")
        ends = list(means)
        if col == "icc":
            dc = v.groupby("units")["dupcor"]
            dcm = [dc.get_group(u).mean() for u in units]
            ax.scatter(dcm, y, marker="D", s=40, color="#f47230", edgecolor="white",
                       lw=1.5, zorder=3, label="duplicateCorrelation consensus")
            ax.legend(frameon=False, fontsize=8, loc="upper right",
                      bbox_to_anchor=(1, 1.02), labelcolor=TEXT)
            ends = [max(a, b) + 0.02 for a, b in zip(means, dcm)]
        for yi, m, e in zip(y, means, ends):
            ax.text(e, yi, f" {m:.2f}", va="center", color=TEXT, fontsize=9)
        ax.set_title(title, color=TEXT, fontsize=10, loc="left")
        ax.set_xlabel("log2-CPM variance" if col != "icc" else "correlation", color=TEXT)
        ax.set_yticks(y, [UNIT_LABEL[u] for u in units])
        ax.set_xlim(0, max(means) * 1.3 if col != "icc" else 1)
        style(ax)
    fig.suptitle("Pooling cells shrinks within-sample variance, so a larger share of what "
                 "remains is between samples (null scenario)",
                 x=0.01, ha="left", color=TEXT, fontsize=11)
    fig.tight_layout()
    fig.savefig(res / "fig1_variance.png", dpi=150)
    plt.close(fig)

    # ── figure 2: null calibration ──
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.2), sharey=True,
                             gridspec_kw={"width_ratios": [1.2, 1]})
    dot_panel(axes[0], null, "fpr05", order, ref=0.05,
              xlabel="fraction of null genes with p < 0.05")
    axes[0].set_xlim(0, max(0.6, null.fpr05.max() * 1.05))
    axes[0].set_title("False-positive rate, no true DE (target 0.05)", color=TEXT,
                      fontsize=10, loc="left")
    if len(eq):
        ge = eq.groupby("method")["fpr05"].mean()
        y = np.arange(len(order))[::-1]
        axes[0].scatter([ge.get(m, np.nan) for m in order], y, s=60,
                        facecolor="none", edgecolor=TEXT2, lw=1.5, zorder=4,
                        label="if every gene had the same donor variance")
        axes[0].legend(frameon=False, fontsize=8, loc="lower right", labelcolor=TEXT)
    dot_panel(axes[1], null, "n_sig", order, xlabel="genes called at BH 0.05 (all false)")
    axes[1].set_xscale("symlog", linthresh=1)
    axes[1].set_xlim(0, max(2000, null.n_sig.max() * 1.5))
    axes[1].set_xticks([0, 1, 10, 100, 1000], ["0", "1", "10", "100", "1000"])
    axes[1].set_title("False discoveries per dataset", color=TEXT, fontsize=10, loc="left")
    legend(fig)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    fig.savefig(res / "fig2_null_calibration.png", dpi=150)
    plt.close(fig)

    # ── figure 3: QQ ──
    fig, ax = plt.subplots(figsize=(5.5, 5))
    pn = pv[(pv.scenario == "null")]
    show = ["wilcoxon_sc", "naive_mc10_rand", "dupcor_sc", "dupcor_mc10_rand",
            "dream_mc10_rand", "edger_pb"]
    for m in [s for s in show if s in order]:
        p = np.sort(pn.loc[pn.method == m, "pvalue"].dropna().to_numpy())
        e = (np.arange(1, len(p) + 1) - 0.5) / len(p)
        ls = {"naive_mc10_rand": ":", "dream_mc10_rand": "--"}.get(m, "-")
        ax.plot(-np.log10(e), -np.log10(np.maximum(p, 1e-300)), lw=2, ls=ls,
                color=FAMILY_COLOR[METHODS[m][1]], label=METHODS[m][0])
    lim = -np.log10(0.5 / len(p))
    ax.plot([0, lim], [0, lim], color=TEXT2, lw=1)
    ax.set_ylim(0, lim * 2.5)
    ax.set_xlabel("expected -log10 p", color=TEXT)
    ax.set_ylabel("observed -log10 p", color=TEXT)
    ax.set_title("Null p-values, all replicates pooled", color=TEXT, fontsize=10, loc="left")
    ax.legend(frameon=False, fontsize=8, labelcolor=TEXT, loc="lower right")
    style(ax)
    ax.grid(axis="y", color=GRID, lw=0.8)
    fig.tight_layout()
    fig.savefig(res / "fig3_null_qq.png", dpi=150)
    plt.close(fig)

    # ── figure 4: power and FDR ──
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.2), sharey=True)
    dot_panel(axes[0], de, "fdr", order, ref=0.05, xlabel="observed FDR at BH 0.05")
    axes[0].set_title("False discovery rate (target 0.05)", color=TEXT, fontsize=10, loc="left")
    axes[0].set_xlim(0, 1)
    dot_panel(axes[1], de, "tpr", order, xlabel="fraction of true DE genes found")
    axes[1].set_title("Power (only meaningful where FDR is controlled)", color=TEXT,
                      fontsize=10, loc="left")
    axes[1].set_xlim(0, 1)
    legend(fig)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    fig.savefig(res / "fig4_power_fdr.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).parent / "results")
