"""
Benchmark: do scagg metacells work as within-sample pseudoreplicates for DE?

For each scenario (null = no true DE, de = 10 % of genes DE) and replicate:

1. simulate a multi-donor dataset (simulate.py)
2. build the units each method tests on:
     sc         single cells
     pb         pseudobulk, one per donor            (scagg.make_pseudobulk)
     mc10_rand  ~10-cell random metacells per donor  (scagg.make_metacells_by_size)
     mc20_rand  ~20-cell random metacells
     mc10_sim   ~10-cell similarity metacells (PCA)
     mc20_sim   ~20-cell similarity metacells
3. within-sample / between-sample variance of each unit type
4. Wilcoxon on single cells (here), limma / edgeR / dream (de_limma.R) and
   DESeq2 (de_deseq2.R) on the units above, all on the same filtered genes.

Usage:
    python run_benchmark.py --out results --reps 16 --jobs 4
Environment:
    RSCRIPT          Rscript with limma, edgeR, variancePartition (default "Rscript")
    RSCRIPT_DESEQ2   Rscript with DESeq2 (default: same as RSCRIPT)
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import io as spio
from scipy import sparse
from scipy.stats import mannwhitneyu

import scagg

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from simulate import SimParams, simulate, params_dict  # noqa: E402

UNIT_SETS = ["sc", "pb", "mc10_rand", "mc20_rand", "mc10_sim", "mc20_sim"]

SCENARIOS = {
    "null": SimParams(frac_de=0.0),
    "de": SimParams(frac_de=0.10),
    # sensitivity check: every gene has the same donor-effect SD, which is the
    # assumption behind duplicateCorrelation's single consensus correlation
    "null_eqvar": SimParams(frac_de=0.0, donor_sd_spread=0.0),
}
SEED_BASE = {"null": 1000, "de": 2000, "null_eqvar": 3000}


# ── helpers ──────────────────────────────────────────────────────────────────

def pca_embedding(counts: np.ndarray, n_hvg: int = 1000, n_pcs: int = 20,
                  seed: int = 0) -> np.ndarray:
    """Standard log-normalise -> HVG -> scale -> PCA, without scanpy."""
    lib = counts.sum(1, keepdims=True)
    x = np.log1p(counts / lib * 1e4)
    mean = x.mean(0)
    var = x.var(0)
    disp = var / np.maximum(mean, 1e-8)
    hvg = np.argsort(-disp * (mean > 0.01))[:n_hvg]
    z = x[:, hvg]
    z = (z - z.mean(0)) / np.maximum(z.std(0), 1e-8)
    z = np.clip(z, -10, 10)
    from sklearn.decomposition import PCA
    return PCA(n_pcs, random_state=seed, svd_solver="randomized").fit_transform(z)


def build_units(counts, obs, seed):
    a = ad.AnnData(X=sparse.csr_matrix(counts), obs=obs.copy())
    a.var_names = [f"g{g}" for g in range(counts.shape[1])]
    a.obsm["X_pca"] = pca_embedding(counts, seed=seed)
    gv = ["cell_type", "sample"]
    meta = ["condition"]
    kw = dict(meta_vars=meta, seed=seed)
    units = {
        "pb": scagg.make_pseudobulk(a, gv, meta_vars=meta),
        "mc10_rand": scagg.make_metacells_by_size(a, gv, 10, **kw),
        "mc20_rand": scagg.make_metacells_by_size(a, gv, 20, **kw),
        "mc10_sim": scagg.make_metacells_by_size(a, gv, 10, method="similarity", **kw),
        "mc20_sim": scagg.make_metacells_by_size(a, gv, 20, method="similarity", **kw),
    }
    out = {"sc": (counts, obs[["sample", "condition"]].assign(n_cells=1))}
    for name, m in units.items():
        X = m.X.toarray() if sparse.issparse(m.X) else np.asarray(m.X)
        o = m.obs[["sample", "condition"]].copy()
        o["n_cells"] = m.obs["n_cells"].values if "n_cells" in m.obs else 1
        out[name] = (np.rint(X).astype(np.int64), o)
    return out


def gene_filter(pb_counts, pb_obs, min_cpm=5.0):
    """Same genes for every method: pseudobulk CPM >= min_cpm in at least as
    many donors as the smaller condition has."""
    cpm = pb_counts / pb_counts.sum(1, keepdims=True) * 1e6
    k = pb_obs["condition"].value_counts().min()
    return (cpm >= min_cpm).sum(0) >= k


def variance_stats(units, keep):
    """Per unit type, per gene: pooled within-sample variance and between-sample
    variance of log2-CPM, the one-way ANOVA intraclass correlation, and the
    variance of a condition contrast if each unit were treated as independent
    (naive) vs the correct one-donor-one-vote variance."""
    rows = []
    for name, (X, o) in units.items():
        X = X[:, keep]
        lib = X.sum(1, keepdims=True)
        y = np.log2((X + 0.5) / (lib + 1.0) * 1e6)
        samples = o["sample"].to_numpy()
        uniq = np.unique(samples)
        n_i = np.array([(samples == s).sum() for s in uniq])
        means = np.vstack([y[samples == s].mean(0) for s in uniq])
        within = None
        if n_i.min() > 1:
            ssw = sum(((y[samples == s] - means[j]) ** 2).sum(0)
                      for j, s in enumerate(uniq))
            msw = ssw / (len(y) - len(uniq))
            grand = y.mean(0)
            msb = (n_i[:, None] * (means - grand) ** 2).sum(0) / (len(uniq) - 1)
            n0 = (n_i.sum() - (n_i ** 2).sum() / n_i.sum()) / (len(uniq) - 1)
            sb = np.maximum((msb - msw) / n0, 0)
            icc = sb / (sb + msw)
            within = msw
        else:
            sb = means.var(0, ddof=1)
            icc = np.full(y.shape[1], np.nan)
        rows.append(dict(
            units=name,
            n_units=len(y),
            units_per_sample=float(np.median(n_i)),
            within_var=float(np.median(within)) if within is not None else 0.0,
            between_var=float(np.median(sb)),
            icc=float(np.nanmedian(icc)) if within is not None else np.nan,
        ))
    return rows


def wilcoxon(sc_counts, sc_obs, keep):
    X = sc_counts[:, keep]
    x = np.log1p(X / X.sum(1, keepdims=True) * 1e4)
    b = (sc_obs["condition"] == "B").to_numpy()
    _, p = mannwhitneyu(x[b], x[~b], axis=0)
    # sign from mean difference
    lfc = x[b].mean(0) - x[~b].mean(0)
    return p, lfc


def write_units(units, keep, gene_names, d: Path):
    for name, (X, o) in units.items():
        sub = d / name
        sub.mkdir(parents=True, exist_ok=True)
        spio.mmwrite(str(sub / "counts.mtx"), sparse.csr_matrix(X[:, keep].T))  # genes x units
        o.to_csv(sub / "obs.csv")
    pd.Series(np.asarray(gene_names)[keep]).to_csv(d / "genes.csv", index=False, header=False)


def run_r(script, rscript, workdir):
    t = time.time()
    r = subprocess.run([rscript, str(HERE / script), str(workdir)],
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"{script} failed in {workdir}:\n{r.stderr[-3000:]}")
    return time.time() - t


# ── one replicate ────────────────────────────────────────────────────────────

def addon_rep(args):
    """Run only de_dupcor_binned.R (added after the main run) for a replicate
    whose other results already exist; same seed, so same data."""
    scen, rep, outdir, keep_tmp = args
    counts, obs, genes = simulate(SCENARIOS[scen], SEED_BASE[scen] + rep)
    units = build_units(counts, obs, SEED_BASE[scen] + rep)
    keep = gene_filter(*units["pb"])
    work = Path(outdir) / "work" / f"{scen}_rep{rep:02d}_addon"
    work.mkdir(parents=True, exist_ok=True)
    write_units({k: units[k] for k in ("pb", "mc10_rand", "mc10_sim")}, keep,
                genes.index.to_numpy(), work)
    run_r("de_dupcor_binned.R", os.environ.get("RSCRIPT", "Rscript"), work)
    res = pd.read_csv(work / "res_binned.csv")
    res = res.merge(genes[["is_de", "lfc"]].rename(columns={"lfc": "true_lfc"}),
                    left_on="gene", right_index=True)
    res.insert(0, "rep", rep)
    res.insert(0, "scenario", scen)
    if not keep_tmp:
        import shutil
        shutil.rmtree(work)
    return scen, rep, res


def one_rep(args):
    scen, rep, outdir, keep_tmp = args
    params = SCENARIOS[scen]
    seed = SEED_BASE[scen] + rep
    counts, obs, genes = simulate(params, seed)
    units = build_units(counts, obs, seed)

    keep = gene_filter(*units["pb"])
    gnames = genes.index.to_numpy()
    work = Path(outdir) / "work" / f"{scen}_rep{rep:02d}"
    work.mkdir(parents=True, exist_ok=True)
    write_units(units, keep, gnames, work)

    timing = {}
    t = time.time()
    p, lfc = wilcoxon(*units["sc"], keep)
    timing["wilcoxon_sc"] = time.time() - t
    pd.DataFrame({"gene": gnames[keep], "method": "wilcoxon_sc", "pvalue": p,
                  "logfc": lfc}).to_csv(work / "res_wilcoxon.csv", index=False)

    rscript = os.environ.get("RSCRIPT", "Rscript")
    timing["R_limma_edger_dream"] = run_r("de_limma.R", rscript, work)
    timing["R_deseq2"] = run_r("de_deseq2.R", os.environ.get("RSCRIPT_DESEQ2", rscript), work)
    timing["R_dupcor_binned"] = run_r("de_dupcor_binned.R", rscript, work)

    res = pd.concat([pd.read_csv(f) for f in sorted(work.glob("res_*.csv"))])
    res = res.merge(genes[["is_de", "lfc"]].rename(columns={"lfc": "true_lfc"}),
                    left_on="gene", right_index=True)
    res.insert(0, "rep", rep)
    res.insert(0, "scenario", scen)

    var_rows = variance_stats(units, keep)
    dupcor = json.loads((work / "dupcor.json").read_text())
    rt = json.loads((work / "timing.json").read_text())
    for r_ in var_rows:
        r_.update(scenario=scen, rep=rep, dupcor=dupcor.get(r_["units"], np.nan))
    timing.update(rt)
    if not keep_tmp:
        import shutil
        shutil.rmtree(work)
    return res, var_rows, dict(scenario=scen, rep=rep, n_cells=len(obs),
                               n_genes_tested=int(keep.sum()), **timing)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(HERE / "results"))
    ap.add_argument("--reps", type=int, default=16)
    ap.add_argument("--scenarios", nargs="+", default=["null", "de"])
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--keep-tmp", action="store_true")
    ap.add_argument("--addon-only", action="store_true",
                    help="only run de_dupcor_binned.R on replicates already in --out")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "params.json").write_text(json.dumps(
        {k: params_dict(v) for k, v in SCENARIOS.items()}, indent=2))

    # each replicate is saved as soon as it finishes, and finished replicates
    # are skipped on a re-run, so an interrupted run can be resumed
    per_rep = out / "per_rep"
    per_rep.mkdir(exist_ok=True)
    if a.addon_only:
        tasks = [(s, r, str(out), a.keep_tmp) for s in a.scenarios for r in range(a.reps)
                 if (per_rep / f"{s}_rep{r:02d}_timing.csv").exists()
                 and not (per_rep / f"{s}_rep{r:02d}_addon_pvalues.csv.gz").exists()]
        with ProcessPoolExecutor(a.jobs) as ex:
            for scen, rep, res in ex.map(addon_rep, tasks):
                res.to_csv(per_rep / f"{scen}_rep{rep:02d}_addon_pvalues.csv.gz", index=False)
                print(f"[bench] addon {scen} rep {rep} done", flush=True)
    else:
        tasks = [(s, r, str(out), a.keep_tmp) for s in a.scenarios for r in range(a.reps)
                 if not (per_rep / f"{s}_rep{r:02d}_timing.csv").exists()]
        run_all(tasks, a.jobs, per_rep)

    for kind, name in [("pvalues.csv.gz", "pvalues.csv.gz"),
                       ("variance.csv", "variance.csv"), ("timing.csv", "timing.csv")]:
        files = sorted(per_rep.glob(f"*_{kind}"))
        # keep_default_na=False so the scenario name "null" is not read as missing
        pd.concat([pd.read_csv(f, keep_default_na=False, na_values=[""])
                   for f in files]).to_csv(out / name, index=False)


def run_all(tasks, jobs, per_rep):
    with ProcessPoolExecutor(jobs) as ex:
        futures = [ex.submit(one_rep, t) for t in tasks]
        for fut in as_completed(futures):
            res, var_rows, t = fut.result()
            stem = per_rep / f"{t['scenario']}_rep{t['rep']:02d}"
            res.to_csv(f"{stem}_pvalues.csv.gz", index=False)
            pd.DataFrame(var_rows).to_csv(f"{stem}_variance.csv", index=False)
            pd.DataFrame([t]).to_csv(f"{stem}_timing.csv", index=False)
            print(f"[bench] {t['scenario']} rep {t['rep']} done "
                  f"({t['n_cells']} cells, {t['n_genes_tested']} genes)", flush=True)


if __name__ == "__main__":
    main()
