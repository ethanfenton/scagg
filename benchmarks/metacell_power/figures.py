"""
README figures for the metacell benchmark, from the sweep results.

    python figures.py results/ figures/

Writes:
  fig1_example_gene.png    one responding gene at three resolutions
  fig2_power.png           genes found vs fraction of cells responding
  fig3_sparsity.png        zeros and within-donor noise vs cells pooled
  fig4_sweet_spot.png      genes found vs cells per metacell
  fig5_false_positives.png false-positive rate with no true effect

Colour = method everywhere: single cells (orange), scagg metacells (blue),
pseudobulk (green-teal). Validated categorical slots 1-3 of the dataviz
reference palette.
"""

from __future__ import annotations

import sys
import zlib
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

SC, MC, PB = "#f47230", "#257de0", "#00b894"
CTRL = "#b4b4b4"
TEXT, TEXT2, GRID = "#191919", "#666666", "#ececec"
DPI = 200

plt.rcParams.update({
    "font.family": "Inter",
    "font.size": 10.5,
    "axes.titlesize": 12,
    "axes.titleweight": "semibold",
    "axes.titlelocation": "left",
    "axes.titlepad": 30,
    "axes.edgecolor": GRID,
    "axes.labelcolor": TEXT2,
    "xtick.color": TEXT2,
    "ytick.color": TEXT2,
    "xtick.labelcolor": TEXT,
    "ytick.labelcolor": TEXT2,
    "text.color": TEXT,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
})


def clean(ax, ygrid=True):
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color("#d6d6d6")
    ax.tick_params(length=0)
    if ygrid:
        ax.grid(axis="y", color=GRID, lw=1)
    ax.set_axisbelow(True)


def subtitle(fig, ax, text):
    ax.text(0, 1.03, text, transform=ax.transAxes, fontsize=9.5, color=TEXT2, va="bottom")


def method_handles(line=False):
    """Legend handles for the three methods (same colour everywhere)."""
    from matplotlib.lines import Line2D
    kw = dict(lw=2.5) if line else dict(lw=0)
    return [Line2D([], [], color=c, marker="o", ms=8, mec="white", mew=1.5, label=l, **kw)
            for c, l in [(SC, "Single cells"), (MC, "scagg metacells"), (PB, "Pseudobulk")]]


def legend(ax, handles, **kw):
    kw.setdefault("loc", "upper right")
    kw.setdefault("frameon", False)
    return ax.legend(handles=handles, fontsize=9.5, labelcolor=TEXT,
                     handletextpad=0.5, borderaxespad=0.2, **kw)


def save(fig, out, name):
    fig.savefig(out / name, dpi=DPI, bbox_inches="tight", pad_inches=0.25)
    plt.close(fig)


# ── data ─────────────────────────────────────────────────────────────────────

def load(res):
    from common import metrics
    pv = pd.read_csv(res / "pvalues.csv.gz", keep_default_na=False, na_values=[""])
    met = metrics(pv)
    noise = pd.read_csv(res / "noise.csv", keep_default_na=False, na_values=[""])
    noise["size"] = noise["size"].astype(str)
    return met, noise


# ── fig 1: example gene ─────────────────────────────────────────────────────

def fig_example(out):
    import anndata as ad
    from scipy import sparse
    import scagg
    from simulate import simulate
    from common import pca_embedding
    from sweep import SCENARIOS, logcpm

    scen, rep = "f30", 0
    seed = zlib.crc32(scen.encode()) % 100_000 * 100 + rep
    counts, obs, genes = simulate(SCENARIOS[scen], seed)
    a = ad.AnnData(X=sparse.csr_matrix(counts), obs=obs.copy())
    a.var_names = genes.index
    a.obsm["X_pca"] = pca_embedding(counts, seed=seed)
    gv = ["cell_type", "sample"]
    mc = scagg.make_metacells_by_size(a, gv, 20, method="similarity", meta_vars=["condition"])
    pb = scagg.make_pseudobulk(a, gv, meta_vars=["condition"])
    dense = lambda m: np.asarray(m.X.toarray() if sparse.issparse(m.X) else m.X)  # noqa: E731

    # same gene-selection rule as analyze_sweep.py
    def tstat(v, grp):
        x, y = v[grp == "A"], v[grp == "B"]
        return (y.mean(0) - x.mean(0)) / np.sqrt(x.var(0, ddof=1) / len(x)
                                                 + y.var(0, ddof=1) / len(y))
    pbc = pb.obs["condition"].to_numpy()
    t_pb = tstat(logcpm(dense(pb)), pbc)
    ymc, smc = logcpm(dense(mc)), mc.obs["sample"].to_numpy()
    q90 = np.vstack([np.quantile(ymc[smc == d], 0.9, axis=0) for d in pb.obs["sample"]])
    t_mc = tstat(q90, pbc)
    mean = counts.mean(0)
    cand = np.nonzero(genes.is_de.to_numpy() & (genes.lfc.to_numpy() > 0)
                      & (t_mc > 4) & (t_pb < 2.5) & (mean > 0.2))[0]
    g = int(cand[np.argmin(np.abs(mean[cand] - np.median(mean[cand])))])

    # show expression as counts per 10k (linear, log axis) for readability
    def per10k(X):
        return X / X.sum(1, keepdims=True) * 1e4

    panels = [
        ("Single cells", "mostly zeros: the signal is buried in sparsity", SC,
         per10k(counts)[:, g], obs["sample"].to_numpy()),
        ("scagg metacells", "20 similar cells each: responders pooled together", MC,
         per10k(dense(mc))[:, g], smc),
        ("Pseudobulk", "one value per donor: response diluted", PB,
         per10k(dense(pb))[:, g], pb.obs["sample"].to_numpy()),
    ]
    donors = pb.obs["sample"].to_numpy()
    cond = dict(zip(donors, pbc))
    rng = np.random.default_rng(1)
    floor = 0.04   # where zeros are drawn on the log axis

    fig, axes = plt.subplots(1, 3, figsize=(13, 4.3), sharey=True)
    for ax, (title, sub, col, y, s) in zip(axes, panels):
        for i, d in enumerate(donors):
            v = y[s == d]
            c = col if cond[d] == "B" else CTRL
            many = len(v) > 60
            jit = rng.uniform(-0.28, 0.28, len(v)) if len(v) > 1 else np.zeros(1)
            vv = np.where(v > 0, v, floor * np.exp(rng.uniform(-0.15, 0.15, len(v))))
            ax.scatter(i + jit, vv, s=7 if many else (26 if len(v) > 1 else 70),
                       color=c, alpha=0.45 if many else 0.95, lw=0, zorder=3)
        ax.axvline(3.5, color="#d6d6d6", lw=1, ls=(0, (2, 3)))
        ax.set_yscale("log")
        ax.set_ylim(0.025, 40)
        ax.set_xlim(-0.6, 7.6)
        ax.set_xticks([1.5, 5.5], ["control donors", "treated donors"])
        ax.set_title(title, color=col)
        subtitle(fig, ax, sub)
        clean(ax)
    from matplotlib.lines import Line2D
    for ax, (_, _, col, _, _) in zip(axes, panels):
        legend(ax, [Line2D([], [], color=CTRL, marker="o", lw=0, ms=7, label="control donor"),
                    Line2D([], [], color=col, marker="o", lw=0, ms=7, label="treated donor")],
               loc="center", bbox_to_anchor=(0.5, 0.27), ncol=2)
    axes[0].set_yticks([floor, 0.1, 1, 10], ["0", "0.1", "1", "10"])
    axes[0].set_ylabel("expression (counts per 10k)")
    fc = np.exp(genes.lfc.iloc[g])
    fig.text(0.01, 1.04, f"One gene, three resolutions. It rises {fc:.1f}× in the 30 % of treated "
             f"cells that respond.", fontsize=13, weight="semibold", ha="left")
    fig.tight_layout()
    save(fig, out, "fig1_example_gene.png")
    return fc


# ── fig 2: power vs responder fraction ──────────────────────────────────────

def fig_power(met, out):
    order = ["f100", "f50", "f30", "f20"]
    x = np.arange(len(order))
    series = [("tail_1", "Single cells", SC), ("tail_20", "scagg metacells", MC),
              ("voom_pb", "Pseudobulk", PB)]
    fig, ax = plt.subplots(figsize=(8.2, 4.6))
    vals = {}
    for m, lab, c in series:
        d = met[met.method == m].groupby("scenario")["power_fdr05"].agg(["mean", "sem"]).loc[order]
        vals[m] = d["mean"].values
        ax.fill_between(x, d["mean"] - d["sem"], d["mean"] + d["sem"], color=c, alpha=0.15, lw=0)
        ax.plot(x, d["mean"], color=c, lw=2.5, marker="o", ms=8, mec="white", mew=2, zorder=3)
    legend(ax, method_handles(line=True))
    # annotate the gap at 30 %
    i = order.index("f30")
    ax.annotate("", xy=(i, vals["tail_20"][i] - 0.02), xytext=(i, vals["voom_pb"][i] + 0.02),
                arrowprops=dict(arrowstyle="<->", color=TEXT2, lw=1))
    ax.text(i + 0.08, (vals["tail_20"][i] + vals["voom_pb"][i]) / 2,
            f"{vals['tail_20'][i] / vals['voom_pb'][i]:.1f}× more", color=TEXT2, fontsize=9.5,
            va="center")
    ax.set_xticks(x, ["100 %", "50 %", "30 %", "20 %"])
    ax.set_xlabel("share of treated cells that respond")
    ax.set_ylabel("true DE genes found (5 % FDR)")
    ax.set_ylim(0, 1)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1], ["0", "25 %", "50 %", "75 %", "100 %"])
    ax.set_xlim(-0.3, len(order) - 0.7)
    ax.set_title("Metacells find partial responses that pseudobulk averages away")
    subtitle(fig, ax, "4 vs 4 donors, 10 simulated datasets per point; shading = ±1 SE")
    clean(ax)
    save(fig, out, "fig2_power.png")
    return vals


# ── fig 3: sparsity ─────────────────────────────────────────────────────────

SIZES = ["1", "3", "5", "10", "20", "50", "pb"]
SIZE_LAB = ["1", "3", "5", "10", "20", "50", "all"]


def size_colors():
    return [SC] + [MC] * 5 + [PB]


def fig_sparsity(noise, out):
    n = noise[noise.scenario == "null"].groupby("size")[["zero_frac", "within_cv"]].mean().loc[SIZES]
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.9))
    x = np.arange(len(SIZES))
    for ax, col, title, fmt in [
        (axes[0], "zero_frac", "Zeros in the data", lambda v: f"{v:.0%}"),
        (axes[1], "within_cv", "Noise within a donor", lambda v: f"{v:.2f}"),
    ]:
        v = n[col].values.copy()
        if col == "within_cv":
            v[-1] = np.nan
        ax.bar(x, np.nan_to_num(v), width=0.62, color=size_colors(), zorder=3)
        for xi, vi in zip(x, v):
            ax.text(xi, (0 if np.isnan(vi) else vi) + (0.012 if col == "zero_frac" else 0.03),
                    "–" if np.isnan(vi) else fmt(vi), ha="center", va="bottom", fontsize=9.5,
                    color=TEXT2 if np.isnan(vi) else TEXT)
        ax.set_xticks(x, SIZE_LAB)
        ax.set_xlabel("cells pooled per unit")
        ax.set_yticks([])
        ax.set_ylim(0, np.nanmax(v) * 1.18)
        ax.set_title(title)
        clean(ax, ygrid=False)
    subtitle(fig, axes[0], "share of zero values, median gene")
    subtitle(fig, axes[1], "coefficient of variation between units of one donor")
    legend(axes[1], method_handles())
    fig.tight_layout()
    save(fig, out, "fig3_sparsity.png")
    return n


# ── fig 4: sweet spot ───────────────────────────────────────────────────────

def fig_sweet(met, out):
    def curve(scen):
        out_ = []
        for s in SIZES:
            m = "voom_pb" if s == "pb" else f"tail_{s}"
            out_.append(met[(met.scenario == scen) & (met.method == m)]["power_fdr05"].mean())
        return np.array(out_)

    from matplotlib.lines import Line2D
    x = np.arange(len(SIZES))
    y = curve("f30")
    fig, ax = plt.subplots(figsize=(8.2, 4.4))
    # shade every metacell size within 2 points of the best one
    mcy = y[1:-1]
    near = np.nonzero(mcy >= np.nanmax(mcy) - 0.02)[0] + 1
    lo, hi = near.min(), near.max()
    ax.axvspan(lo - 0.45, hi + 0.45, color=MC, alpha=0.07, lw=0)
    ax.text((lo + hi) / 2, 0.97, "best here", ha="center", va="top", color=MC, fontsize=9.5,
            weight="semibold")
    ax.plot(x[:-1], y[:-1], color=MC, lw=2.5, zorder=3)
    ax.plot(x[-2:], y[-2:], color=MC, lw=1.5, ls=(0, (2, 2)), zorder=2)
    ax.scatter(x, y, s=70, color=size_colors(), edgecolor="white", lw=2, zorder=4)
    legend(ax, method_handles() + [Line2D([], [], color=MC, lw=2.5,
                                          label="genes found, 30 % of\ntreated cells respond")],
           loc="upper left", frameon=True, facecolor="white", edgecolor="none", framealpha=1)
    ax.set_xticks(x, SIZE_LAB)
    ax.set_xlabel("cells pooled per unit   (1 = single cells, all = pseudobulk)")
    ax.set_ylabel("true DE genes found (5 % FDR)")
    ax.set_ylim(0, 1)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1], ["0", "25 %", "50 %", "75 %", "100 %"])
    ax.set_xlim(-0.4, len(SIZES) - 0.6)
    ax.set_title("Too few cells stay sparse; too many dilute the responders")
    subtitle(fig, ax, "30 % of treated cells respond; ~150–500 cells per donor. "
                      "Larger datasets need larger metacells.")
    clean(ax)
    save(fig, out, "fig4_sweet_spot.png")


# ── fig 5: false positives ──────────────────────────────────────────────────

def fig_null(met, out):
    rows = [("tail_1", "Single cells\n(donor-level test)", SC),
            ("tail_20", "scagg metacells\n(donor-level test)", MC),
            ("voom_pb", "Pseudobulk\n(limma-voom)", PB)]
    d = met[met.scenario == "null"].groupby("method")["fpr05"].mean()
    labs = [r[1] for r in rows]
    vals = [d[r[0]] for r in rows]
    cols = [r[2] for r in rows]
    if "wilcoxon_sc" in d.index:
        labs = ["Single cells\n(Wilcoxon, cells as\nreplicates)"] + labs
        vals = [d["wilcoxon_sc"]] + vals
        cols = ["#f9b391"] + cols
    fig, ax = plt.subplots(figsize=(8.2, 3.6))
    y = np.arange(len(vals))[::-1]
    ax.barh(y, vals, height=0.55, color=cols, zorder=3)
    for yi, v in zip(y, vals):
        ax.text(v + 0.006, yi, f"{v:.1%}", va="center", fontsize=10)
    ax.axvline(0.05, color=TEXT2, lw=1, ls=(0, (3, 3)), zorder=4)
    ax.text(0.05, y[-1] - 0.5, "target 5 %", ha="center", va="top", fontsize=9, color=TEXT2)
    ax.set_yticks(y, labs)
    ax.set_xticks([])
    ax.set_xlim(0, max(vals) * 1.15)
    ax.set_title("No true effect: how often is a gene called significant?")
    subtitle(fig, ax, "fraction of genes with p < 0.05 when nothing changes")
    clean(ax, ygrid=False)
    ax.spines["bottom"].set_visible(False)
    ax.tick_params(axis="y", labelcolor=TEXT)
    save(fig, out, "fig5_false_positives.png")


def main(res, out):
    res, out = Path(res), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    met, noise = load(res)
    fc = fig_example(out)
    vals = fig_power(met, out)
    n = fig_sparsity(noise, out)
    fig_sweet(met, out)
    fig_null(met, out)
    met.to_csv(res / "metrics_per_rep.csv", index=False)
    print(f"example gene fold change {fc:.2f}")


if __name__ == "__main__":
    main(*sys.argv[1:])
