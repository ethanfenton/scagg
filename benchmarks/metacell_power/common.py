"""Helpers shared by sweep.py and figures.py."""

from __future__ import annotations

import numpy as np
import pandas as pd


def pca_embedding(counts: np.ndarray, n_hvg: int = 1000, n_pcs: int = 20,
                  seed: int = 0) -> np.ndarray:
    """Standard log-normalise -> HVG -> scale -> PCA, without scanpy."""
    from sklearn.decomposition import PCA
    lib = counts.sum(1, keepdims=True)
    x = np.log1p(counts / lib * 1e4)
    mean, var = x.mean(0), x.var(0)
    disp = var / np.maximum(mean, 1e-8)
    hvg = np.argsort(-disp * (mean > 0.01))[:n_hvg]
    z = x[:, hvg]
    z = (z - z.mean(0)) / np.maximum(z.std(0), 1e-8)
    z = np.clip(z, -10, 10)
    return PCA(n_pcs, random_state=seed, svd_solver="randomized").fit_transform(z)


def gene_filter(pb_counts, pb_obs, min_cpm=5.0):
    """Same genes for every method: pseudobulk CPM >= min_cpm in at least as
    many donors as the smaller condition has."""
    cpm = pb_counts / pb_counts.sum(1, keepdims=True) * 1e6
    k = pb_obs["condition"].value_counts().min()
    return (cpm >= min_cpm).sum(0) >= k


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1)
    return out


def power_at_fdr(p, truth, right_sign, target):
    """Share of true DE genes found when genes are ranked by p and cut where
    the true false discovery proportion first exceeds *target*."""
    o = np.argsort(p, kind="stable")
    hit = (truth & right_sign)[o]
    k = np.arange(1, len(p) + 1)
    ok = np.nonzero(np.cumsum(~hit) / k <= target)[0]
    if len(ok) == 0:
        return 0.0
    return float(np.cumsum(hit)[ok[-1]] / max(truth.sum(), 1))


def metrics(pv: pd.DataFrame) -> pd.DataFrame:
    """Per scenario x replicate x method: null false-positive rate, power and
    FDR at BH 0.05, and power at a matched 5 % observed FDR."""
    rows = []
    for (scen, rep, m), d in pv.groupby(["scenario", "rep", "method"]):
        p = d["pvalue"].fillna(1).to_numpy()
        truth = d["is_de"].to_numpy().astype(bool)
        rs = np.sign(d["logfc"].to_numpy()) == np.sign(d["true_lfc"].to_numpy())
        sig = bh(p) < 0.05
        tp = sig & truth & rs
        rows.append(dict(
            scenario=scen, rep=rep, method=m,
            fpr05=float((p[~truth] < 0.05).mean()),
            power_bh=float(tp.sum() / truth.sum()) if truth.any() else np.nan,
            fdr_bh=float((sig.sum() - tp.sum()) / max(sig.sum(), 1)),
            power_fdr05=power_at_fdr(p, truth, rs, 0.05) if truth.any() else np.nan,
        ))
    return pd.DataFrame(rows)
