"""A small, readable re-implementation of limma's moderated t-test in Python.

It follows Smyth (2004), "Linear models and empirical Bayes methods for assessing
differential expression in microarray experiments", Stat Appl Genet Mol Biol 3:3,
and the same steps as limma's lmFit() -> eBayes() -> topTable():

1. Fit an ordinary least-squares linear model to every gene.
2. Look at all the per-gene residual variances together and estimate a prior:
   a prior variance s0^2 and prior degrees of freedom d0 (method of moments on
   the F-distribution of the variances, as in limma's fitFDist()).
3. Shrink each gene's variance toward s0^2 ("empirical Bayes moderation").
4. Moderated t = log fold change / (moderated sd * unscaled standard error),
   with d0 + residual df degrees of freedom.
5. Benjamini-Hochberg false discovery rate (FDR) across genes.

It was checked against R limma 3.62.2 on the real data (see
results/limma_crosscheck_summary.csv and scripts/crosscheck_limma.R) and against
scipy t-tests (tests/test_limma_lite.py).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import special, stats


def trigamma_inverse(x: float, tol: float = 1e-12, max_iter: int = 50) -> float:
    """Solve trigamma(y) = x for y (Newton iteration on 1/trigamma, as in limma)."""
    if x > 1e7:
        return 1.0 / np.sqrt(x)
    if x < 1e-6:
        return 1.0 / x
    y = 0.5 + 1.0 / x
    for _ in range(max_iter):
        tri = special.polygamma(1, y)
        dif = tri * (1.0 - tri / x) / special.polygamma(2, y)
        y = y + dif
        if -dif / y < tol:
            break
    return float(y)


def fit_f_dist(s2: np.ndarray, df: float) -> tuple[float, float]:
    """Estimate the scaled-F prior for variances: returns (s0_squared, d0).

    Method of moments on log(s2), following limma::fitFDist() with a single
    residual df shared by all genes.
    """
    s2 = np.asarray(s2, dtype=float)
    s2 = s2[np.isfinite(s2)]
    n = s2.size
    if n < 2:
        return float(np.mean(s2)) if n else np.nan, 0.0
    # Variances of exactly zero would give log(0); limma floors them the same way.
    floor = 1e-5 * np.median(s2)
    s2 = np.maximum(s2, floor)
    z = np.log(s2)
    e = z - special.digamma(df / 2) + np.log(df / 2)
    emean = e.mean()
    evar = ((e - emean) ** 2).sum() / (n - 1) - special.polygamma(1, df / 2)
    if evar > 0:
        d0 = 2.0 * trigamma_inverse(evar)
        s0_sq = float(np.exp(emean + special.digamma(d0 / 2) - np.log(d0 / 2)))
    else:
        d0 = np.inf
        s0_sq = float(np.exp(emean))
    return s0_sq, float(d0)


def bh_fdr(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values."""
    p = np.asarray(p, dtype=float)
    n = p.size
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(ranked, 1.0)
    return out


def moderated_t_test(
    expr: pd.DataFrame,
    design: pd.DataFrame,
    contrast: np.ndarray | pd.Series,
    moderate: bool = True,
) -> pd.DataFrame:
    """Fit a linear model per gene and test one contrast with limma-style moderation.

    expr:     genes x samples (log2 scale), columns in the same order as design rows.
    design:   samples x coefficients (full-rank design matrix).
    contrast: weights over the design columns (e.g. +1 for the group of interest, -1 for reference).
    moderate: if False, return the ordinary (unmoderated) t-test, used for checking.
    """
    Y = np.asarray(expr.values, dtype=float)
    X = np.asarray(design.values, dtype=float)
    c = np.asarray(contrast, dtype=float)
    n_samples, n_coef = X.shape
    if Y.shape[1] != n_samples:
        raise ValueError("expr columns and design rows must match")
    rank = np.linalg.matrix_rank(X)
    if rank < n_coef:
        raise ValueError("design matrix is not full rank")
    df_resid = n_samples - rank

    xtx_inv = np.linalg.inv(X.T @ X)
    beta = Y @ X @ xtx_inv  # genes x coefficients (xtx_inv is symmetric)
    resid = Y - beta @ X.T
    s2 = (resid**2).sum(axis=1) / df_resid

    log_fc = beta @ c
    unscaled_se = float(np.sqrt(c @ xtx_inv @ c))

    if moderate:
        s0_sq, d0 = fit_f_dist(s2, df_resid)
        if np.isinf(d0):
            s2_post = np.full_like(s2, s0_sq)
            df_total = np.inf
        else:
            s2_post = (d0 * s0_sq + df_resid * s2) / (d0 + df_resid)
            df_total = d0 + df_resid
        # limma caps the total df at the number of observations summed over genes.
        df_total = min(df_total, s2.size * df_resid)
    else:
        s0_sq, d0 = np.nan, 0.0
        s2_post = s2
        df_total = df_resid

    t = log_fc / (np.sqrt(s2_post) * unscaled_se)
    p = 2 * stats.t.sf(np.abs(t), df_total)

    out = pd.DataFrame(
        {
            "log2FC": log_fc,
            "AveExpr": Y.mean(axis=1),
            "t": t,
            "P": p,
            "FDR": bh_fdr(p),
            "sigma": np.sqrt(s2),
            "se_log2FC": np.sqrt(s2_post) * unscaled_se,
        },
        index=expr.index,
    )
    out.attrs.update({"df_residual": df_resid, "df_prior": d0, "s2_prior": s0_sq, "df_total": df_total})
    return out
