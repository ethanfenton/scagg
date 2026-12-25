"""
Summary tables and figures for the grid benchmark.

    python figures.py results figures

Reads results/per_rep/*.csv.gz (written by grid.py) if present, otherwise
results/metrics_per_rep.csv. Writes:
  results/metrics_per_rep.csv  per scenario x replicate x method metrics
  results/summary.md           every setting, method and metric
  figures/fig_patterns.png     README figure: one setting, three gene patterns
  figures/fig_grid.png         every setting (20-cell metacells)

Colours follow benchmarks/metacell_power: similarity metacells blue,
pseudobulk teal; randomly grouped metacells are a light blue.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "metacell_power"))
import figures as base  # shared style: fonts, colours, helpers
from common import metrics

plt = base.plt
SIM, RND, PB = base.MC, "#a9cbf2", base.PB
METHODS = [  # (column in results, label, colour)
    ("tail_similarity_20", "Metacells grouped by similarity", SIM),
    ("tail_random_20", "Metacells grouped randomly", RND),
    ("voom_pb", "Pseudobulk", PB),
]
LABEL = {"tail_similarity_10": "Similarity, 10 cells", "tail_similarity_20": "Similarity, 20 cells",
         "tail_random_10": "Random, 10 cells", "tail_random_20": "Random, 20 cells",
         "voom_pb": "Pseudobulk"}
PATTERNS = {
    "shared": "Same genes in\nevery responding cell",
    "mod_state": "Different genes in different cells,\npartly tied to cell state",
    "mod_rand": "Different genes in different cells,\nunrelated to cell state",
}
EFFECTS = {"small": "Small change (1.3–2.7×)", "medium": "Medium change (2–7×)",
           "large": "Large change (4.5–20×)"}
README_SETTING = ("medium", 0.3)


def load(res: Path) -> pd.DataFrame:
    files = sorted((res / "per_rep").glob("*.csv.gz"))
    if files:
        pv = pd.concat(pd.read_csv(f, keep_default_na=False, na_values=[""]) for f in files)
        met = metrics(pv)
        met.to_csv(res / "metrics_per_rep.csv", index=False)
    else:
        met = pd.read_csv(res / "metrics_per_rep.csv", keep_default_na=False, na_values=[""])
    return met


def split(met):
    de = met[met.scenario != "null"].copy()
    de[["pattern", "effect", "frac"]] = de.scenario.str.split("|", expand=True)
    de["frac"] = de.frac.astype(float)
    return de, met[met.scenario == "null"]


def write_summary(de, null, res):
    cols = list(LABEL)
    with open(res / "summary.md", "w") as f:
        f.write("# Grid benchmark: full results\n\n"
                "Mean over 10 simulated datasets per setting (4 control vs 4 treated "
                "donors). Power = share of true DE genes found at a matched 5 % observed "
                "FDR (genes ranked by p, cut where the true false discovery proportion "
                "first passes 5 %).\n\n")
        for p, name in PATTERNS.items():
            name = name.replace(",\n", ", ").replace("\n", " ")
            t = (de[de.pattern == p].groupby(["effect", "frac", "method"]).power_fdr05.mean()
                 .unstack("method")[cols].rename(columns=LABEL))
            t = t.reindex(list(EFFECTS), level=0)
            t.index = [f"{e}, {int(fr * 100)} %" for e, fr in t.index]
            f.write(f"## {name}: power at 5 % FDR\n\n{t.round(3).to_markdown()}\n\n")
        t = (de.groupby(["pattern", "effect", "frac", "method"]).fdr_bh.mean()
             .unstack("method")[cols].rename(columns=LABEL))
        t.index = [f"{p}, {e}, {int(fr * 100)} %" for p, e, fr in t.index]
        f.write("## Observed FDR at BH 0.05\n\nSettings where a method makes only a "
                "handful of calls give noisy values (one false call in ten = 0.1).\n\n"
                f"{t.round(3).to_markdown()}\n\n")
        t = null.groupby("method").fpr05.mean()[cols].rename(index=LABEL)
        f.write("## Null (no true DE): share of genes with p < 0.05 (target 5 %)\n\n"
                f"{t.round(3).to_frame().to_markdown()}\n")


def fig_patterns(de, out):
    e, fr = README_SETTING
    d = de[(de.effect == e) & (de.frac == fr)]
    fig, ax = plt.subplots(figsize=(8.6, 4.6))
    w = 0.26
    for j, (m, lab, c) in enumerate(METHODS):
        s = d[d.method == m].groupby("pattern").power_fdr05.agg(["mean", "sem"]).loc[list(PATTERNS)]
        x = np.arange(len(PATTERNS)) + (j - 1) * w
        ax.bar(x, s["mean"], w * 0.92, color=c, label=lab, zorder=2)
        ax.errorbar(x, s["mean"], s["sem"], fmt="none", ecolor=base.TEXT2, elinewidth=1,
                    capsize=0, zorder=3)
        for xi, v, se in zip(x, s["mean"], s["sem"]):
            ax.text(xi, v + se + 0.015, f"{int(v * 100 + 0.5)} %", ha="center", va="bottom",
                    fontsize=9.5, color=base.TEXT, weight="semibold" if j == 0 else "normal")
    ax.set_xticks(np.arange(len(PATTERNS)), list(PATTERNS.values()), fontsize=9.5)
    ax.set_ylabel("true DE genes found (5 % FDR)")
    ax.set_ylim(0, 0.75)
    ax.set_yticks([0, 0.25, 0.5, 0.75], ["0", "25 %", "50 %", "75 %"])
    ax.set_title("Grouping similar cells is what finds the partial response")
    base.subtitle(fig, ax, f"{int(fr * 100)} % of treated cells respond, 2–7× change; "
                           "metacells of 20 cells; 10 datasets per bar, ±1 SE")
    ax.legend(frameon=False, fontsize=9.5, loc="upper right", labelcolor=base.TEXT)
    base.clean(ax)
    base.save(fig, out, "fig_patterns.png")


def fig_grid(de, out):
    fig, axes = plt.subplots(3, 3, figsize=(11.5, 10), sharey=True)
    for i, (p, pname) in enumerate(PATTERNS.items()):
        for j, (e, ename) in enumerate(EFFECTS.items()):
            ax = axes[i, j]
            for m, lab, c in METHODS:
                s = (de[(de.pattern == p) & (de.effect == e) & (de.method == m)]
                     .groupby("frac").power_fdr05.agg(["mean", "sem"]))
                x = s.index * 100
                ax.fill_between(x, s["mean"] - s["sem"], s["mean"] + s["sem"], color=c,
                                alpha=0.18, lw=0)
                rnd = m.startswith("tail_random")
                ax.plot(x, s["mean"], color=c, lw=2.2, marker="o", ms=5.5, mec="white",
                        mew=1.2, ls="--" if rnd else "-",
                        label=lab if (i, j) == (0, 0) else None, zorder=4 if rnd else 3)
            ax.set_xticks([10, 20, 30, 50, 100])
            ax.set_xlim(5, 105)
            ax.set_ylim(0, 1)
            ax.set_yticks([0, 0.5, 1], ["0", "50 %", "100 %"])
            ax.set_title(ename if i == 0 else "", fontsize=10.5, pad=8)
            if j == 0:
                ax.set_ylabel(pname + "\n\ngenes found (5 % FDR)", fontsize=9.5)
            if i == 2:
                ax.set_xlabel("treated cells that respond (%)")
            base.clean(ax)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper center", ncol=3,
               frameon=False, fontsize=10, bbox_to_anchor=(0.5, 1.02))
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    base.save(fig, out, "fig_grid.png")


def main(res, out):
    res, out = Path(res), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    de, null = split(load(res))
    write_summary(de, null, res)
    fig_patterns(de, out)
    fig_grid(de, out)


if __name__ == "__main__":
    main(*(sys.argv[1:3] if len(sys.argv) > 2 else ("results", "figures")))
