"""A real held-out test on Escherichia coli.

v1 derived its motif list from the 300-sequence set and then "applied the
findings" to 49 E. coli genes.  That is not a validation for two reasons.
The *Escherichia* rows are inside the discovery set -- three gene IDs appear in
both files and six K-12 rows sit in the 300 -- so the test set is not
independent of the training set.  And the second motif list was itself read off
the most frequent k-mers of the same data, which makes the exercise circular:
the k-mers were picked because they were frequent, then found to be frequent.

Here the discovery set excludes every *Escherichia* row, motifs are fixed
before the test set is touched, and the test is scored against three negative
controls:

``shuffled``
    the same E. coli windows, dinucleotide-shuffled;
``far_upstream``
    the 30 nt at the far end of the same 150 nt fetch, 121 to 150 nt 5' of the
    start codon: the same genome and much the same composition, but too far
    from the start to act as a ribosome binding site.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .nulls import dinucleotide_shuffle
from .stats import empirical_p


def drop_lineage(df: pd.DataFrame, genus: str = "Escherichia") -> pd.DataFrame:
    return df[~df["species"].str.startswith(genus)].copy()


def roc(scores: np.ndarray, labels: np.ndarray):
    """ROC curve and AUC for scores where *lower* means a stronger prediction."""
    order = np.argsort(scores)
    labels = np.asarray(labels)[order]
    tp = np.cumsum(labels)
    fp = np.cumsum(1 - labels)
    tpr = tp / max(tp[-1], 1)
    fpr = fp / max(fp[-1], 1)
    auc = float(np.trapezoid(tpr, fpr)) if hasattr(np, "trapezoid") else float(np.trapz(tpr, fpr))
    return fpr, tpr, auc


def negative_control_windows(df: pd.DataFrame, seed: int) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for _, r in df.iterrows():
        rows.append(dict(kind="shuffled", window=dinucleotide_shuffle(r["window"], rng),
                         gene=r["gene"], species=r["species"]))
    return pd.DataFrame(rows)


def compare(real_scores: np.ndarray, control_scores: np.ndarray, seed: int = 0):
    """Is the real set more favourable than the control?  Lower score is better."""
    pooled = np.concatenate([real_scores, control_scores])
    labels = np.concatenate([np.ones_like(real_scores), np.zeros_like(control_scores)])
    _, _, auc = roc(pooled, labels)
    rng = np.random.default_rng(seed)
    null = np.empty(2000)
    for i in range(null.size):
        perm = rng.permutation(labels)
        null[i] = roc(pooled, perm)[2]
    return dict(auc=auc, p=empirical_p(auc, null),
                median_real=float(np.median(real_scores)),
                median_control=float(np.median(control_scores)))
