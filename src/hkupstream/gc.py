"""Separating a G-rich motif from the GC content it sits in.

Window GC in this dataset runs from 0.09 to 0.79.  A purine-rich k-mer such as
AGGAGG is expected more often in a GC-rich genome for compositional reasons
alone, so "this motif is frequent" and "this motif is functional" are not the
same statement, and v1 never separated them.

Two things are done here.  First, motif presence is modelled as a function of
genome GC with logistic regression, so the slope says how much of the signal
is composition.  Second, the composition-matched null of :mod:`nulls` is
applied within GC strata, so enrichment is measured against sequences of the
same composition rather than against the dataset mean.
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def logistic_fit(x: np.ndarray, y: np.ndarray, iterations: int = 200):
    """Newton--Raphson logistic regression of ``y`` on ``x`` with an intercept.

    Returns ``(intercept, slope, standard_error_of_slope)``.  Implemented here
    rather than pulled from statsmodels so that the repository has one fewer
    dependency and the arithmetic is visible.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    X = np.column_stack([np.ones_like(x), x])
    beta = np.zeros(2)
    for _ in range(iterations):
        eta = X @ beta
        p = 1.0 / (1.0 + np.exp(-eta))
        w = np.clip(p * (1 - p), 1e-9, None)
        z = eta + (y - p) / w
        wx = X * w[:, None]
        hessian = X.T @ wx
        new = np.linalg.solve(hessian, wx.T @ z)
        if np.max(np.abs(new - beta)) < 1e-9:
            beta = new
            break
        beta = new
    eta = X @ beta
    p = 1.0 / (1.0 + np.exp(-eta))
    w = np.clip(p * (1 - p), 1e-9, None)
    cov = np.linalg.inv(X.T @ (X * w[:, None]))
    return float(beta[0]), float(beta[1]), float(np.sqrt(cov[1, 1]))


def gc_strata(gc: np.ndarray, n_strata: int = 4) -> np.ndarray:
    """Label each sequence with a GC quartile, so enrichment can be measured within."""
    edges = np.quantile(gc, np.linspace(0, 1, n_strata + 1))
    edges[0] -= 1e-9
    return np.digitize(gc, edges[1:-1])


def motif_vs_gc(df: pd.DataFrame, motif: str, gc_column: str = "genome_gc") -> dict:
    present = df["window"].str.contains(motif, regex=False).to_numpy(dtype=float)
    gc = df[gc_column].to_numpy(dtype=float)
    ok = ~np.isnan(gc)
    intercept, slope, se = logistic_fit(gc[ok], present[ok])
    return dict(motif=motif, n=int(ok.sum()), intercept=intercept, slope=slope,
                slope_se=se, z=slope / se if se else np.nan,
                odds_ratio_per_10pct_gc=float(np.exp(slope * 0.10)),
                fraction_present=float(present[ok].mean()))
