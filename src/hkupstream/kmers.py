"""k-mer statistics, counted per sequence.

v1 counted every overlapping occurrence and pooled all windows, so one window
could contribute several times to the same k-mer and a homopolymer run counted
once per offset.  "Times seen" was therefore not a number of sequences, and the
largest value over all k-mers of a given length -- the statistic v1 reported --
is a maximum over thousands of correlated counts, which is far above the mean
even when nothing is conserved.

Here the unit is the sequence: a k-mer either occurs in a window or it does not.
Enrichment is always against a null model, and the maximum statistic is
compared with the maximum under the same null, which is the only honest way to
read it.
"""
from __future__ import annotations

from collections import Counter

import numpy as np
import pandas as pd

from .nulls import shuffled_sets
from .stats import benjamini_hochberg, empirical_p


def presence_counts(windows: list[str], k: int) -> Counter:
    """How many windows contain each k-mer at least once."""
    c = Counter()
    for w in windows:
        c.update({w[i:i + k] for i in range(len(w) - k + 1)})
    return c


def occurrence_counts(windows: list[str], k: int) -> Counter:
    """Every overlapping occurrence, as v1 counted them.  Kept for the audit."""
    c = Counter()
    for w in windows:
        for i in range(len(w) - k + 1):
            c[w[i:i + k]] += 1
    return c


def weighted_presence(windows: list[str], weights: np.ndarray, k: int) -> dict[str, float]:
    """Presence counts with a weight per sequence (see :mod:`dereplicate`)."""
    out: dict[str, float] = {}
    for w, wt in zip(windows, weights):
        for kmer in {w[i:i + k] for i in range(len(w) - k + 1)}:
            out[kmer] = out.get(kmer, 0.0) + float(wt)
    return out


def enrichment(windows: list[str], k: int, null: str, n_null: int, seed: int,
               min_sequences: int = 5) -> pd.DataFrame:
    """Observed vs null presence for every k-mer of length ``k``.

    Returns one row per k-mer with the observed number of windows containing
    it, the null mean, a ratio, a permutation p-value and a BH q-value.
    """
    obs = presence_counts(windows, k)
    keep = [m for m, c in obs.items() if c >= min_sequences]
    if not keep:
        return pd.DataFrame(columns=["kmer", "observed", "null_mean", "null_sd",
                                     "ratio", "p", "q"])
    idx = {m: i for i, m in enumerate(keep)}
    draws = np.zeros((n_null, len(keep)), dtype=np.int32)
    for r, shuffled in enumerate(shuffled_sets(windows, null, n_null, seed)):
        c = presence_counts(shuffled, k)
        for m, i in idx.items():
            draws[r, i] = c.get(m, 0)
    observed = np.array([obs[m] for m in keep], dtype=float)
    null_mean = draws.mean(axis=0)
    null_sd = draws.std(axis=0, ddof=1)
    p = np.array([empirical_p(observed[i], draws[:, i]) for i in range(len(keep))])
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = observed / null_mean
    out = pd.DataFrame(dict(kmer=keep, observed=observed, null_mean=null_mean,
                            null_sd=null_sd, ratio=ratio, p=p))
    out["q"] = benjamini_hochberg(out["p"].to_numpy())
    return out.sort_values(["q", "p", "observed", "kmer"],
                           ascending=[True, True, False, True],
                           kind="mergesort", ignore_index=True)


def max_statistic_vs_null(windows: list[str], k: int, null: str, n_null: int, seed: int):
    """v1's statistic, read correctly.

    v1 reported ``max_m count(m)`` for each length and treated a large value as
    evidence of conservation.  The same maximum under a null model says what
    that number looks like when nothing is conserved.
    """
    obs = max(occurrence_counts(windows, k).values())
    null_max = []
    for shuffled in shuffled_sets(windows, null, n_null, seed):
        null_max.append(max(occurrence_counts(shuffled, k).values()))
    null_max = np.asarray(null_max, dtype=float)
    return dict(k=k, observed_max=float(obs), null_max_mean=float(null_max.mean()),
                null_max_p95=float(np.quantile(null_max, 0.95)),
                p=empirical_p(obs, null_max))

def null_pass(windows: list[str], ks: list[int], null: str, n_null: int, seed: int,
              weights: np.ndarray | None = None):
    """One pass over the null, collecting every statistic for every length in ``ks``.

    Shuffling once per k-mer length would multiply the work by ``len(ks)`` and
    buy nothing: the same shuffled sets are a valid null for all of them.  For
    each shuffled set this records, per length, the per-k-mer presence counts and
    the largest overlapping-occurrence count, which is v1's statistic.
    """
    presence: dict[int, list] = {k: [] for k in ks}
    maxima: dict[int, list[int]] = {k: [] for k in ks}
    for shuffled in shuffled_sets(windows, null, n_null, seed):
        for k in ks:
            if weights is None:
                presence[k].append(presence_counts(shuffled, k))
            else:
                presence[k].append(weighted_presence(shuffled, weights, k))
            maxima[k].append(max(occurrence_counts(shuffled, k).values()))
    return presence, maxima


def enrichment_from_null(windows: list[str], k: int, null_presence: list,
                         min_sequences: int = 5,
                         weights: np.ndarray | None = None) -> pd.DataFrame:
    """Per-k-mer enrichment using null draws already computed by :func:`null_pass`.

    With ``weights`` the observed and null counts are both sums of weights, so
    the lineage correction applies to the test and not only to a reported
    column.  ``min_sequences`` then counts unweighted carriers, so that the
    filter does not depend on the weighting.
    """
    raw = presence_counts(windows, k)
    obs = weighted_presence(windows, weights, k) if weights is not None else raw
    keep = [m for m, c in raw.items() if c >= min_sequences]
    if not keep:
        return pd.DataFrame(columns=["kmer", "observed", "null_mean", "null_sd",
                                     "ratio", "p", "q"])
    draws = np.array([[c.get(m, 0) for m in keep] for c in null_presence], dtype=float)
    observed = np.array([obs.get(m, 0) for m in keep], dtype=float)
    null_mean, null_sd = draws.mean(axis=0), draws.std(axis=0, ddof=1)
    p = np.array([empirical_p(observed[i], draws[:, i]) for i in range(len(keep))])
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = observed / null_mean
    out = pd.DataFrame(dict(kmer=keep, observed=observed, null_mean=null_mean,
                            null_sd=null_sd, ratio=ratio, p=p,
                            carriers=[raw[m] for m in keep]))
    out["q"] = benjamini_hochberg(out["p"].to_numpy())
    # Ties in q and p are common, and an unstable sort puts tied rows in a
    # different order from run to run, so the file changes while every number
    # in it stays the same.  A stable sort with the k-mer as the final key
    # makes the output byte-identical across runs.
    return out.sort_values(["q", "p", "observed", "kmer"],
                           ascending=[True, True, False, True],
                           kind="mergesort", ignore_index=True)


def max_statistic_from_null(windows: list[str], k: int, null_maxima: list[int]) -> dict:
    """v1's maximum-count statistic against null maxima from :func:`null_pass`."""
    obs = max(occurrence_counts(windows, k).values())
    arr = np.asarray(null_maxima, dtype=float)
    return dict(k=k, observed_max=float(obs), null_max_mean=float(arr.mean()),
                null_max_p95=float(np.quantile(arr, 0.95)),
                p=empirical_p(obs, arr))
