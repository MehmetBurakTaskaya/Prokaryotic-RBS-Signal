"""One nested model in place of four counting regimes.

The four regimes of :mod:`hkupstream.dereplicate` show that the 2023 result is
an artefact, and they do it in a way anyone can check by eye.  What they cannot
do is answer the next question: of the variation that is left, how much sits
between phyla, how much between orders inside a phylum, and how much between
genes inside one genome?  That is a variance-components question, and the
honest way to answer it is one model with nested random intercepts rather than
several ad-hoc recounts.

``variance_components`` fits

    value ~ 1 + (1 | level_1) + (1 | level_1:level_2) + ...

by REML and reports each level's variance as a share of the total.  A signal
that lives at the phylum level and a signal that lives gene by gene are
different claims about biology, and the shares separate them.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

try:
    import statsmodels.formula.api as smf
except ImportError:                                  # pragma: no cover
    smf = None

DEFAULT_LEVELS = ("phylum", "order", "genus")


def nested_keys(df: pd.DataFrame, levels) -> pd.DataFrame:
    """Make each level's key unique within its parent, so nesting is explicit.

    Two orders in different phyla can share a name in a sloppy table, and a
    model told to treat them as one group would pool unrelated rows.
    """
    out = pd.DataFrame(index=df.index)
    running = None
    for level in levels:
        key = df[level].astype(str)
        running = key if running is None else running + " | " + key
        out[level] = running.values
    return out


def variance_components(df: pd.DataFrame, value: str,
                        levels=DEFAULT_LEVELS) -> pd.DataFrame:
    """Share of the variance in ``value`` sitting at each taxonomic level."""
    if smf is None:                                  # pragma: no cover
        raise RuntimeError("statsmodels is not installed")
    levels = [l for l in levels if l in df.columns]
    work = df[[value, *levels]].dropna().copy()
    keys = nested_keys(work, levels)
    for level in levels:
        work[level] = keys[level]
    work["_all"] = 1

    vc = {level: f"0 + C({level})" for level in levels}
    model = smf.mixedlm(f"{value} ~ 1", work, groups="_all", vc_formula=vc)
    fit = model.fit(reml=True, method="lbfgs")

    # statsmodels orders the variance components by name, not by the order they
    # were given, so they are looked up by name rather than by position.
    names = list(fit.model.exog_vc.names)
    rows = []
    for level in levels:
        rows.append(dict(level=level,
                         n_groups=work[level].nunique(),
                         variance=float(fit.vcomp[names.index(level)])))
    rows.append(dict(level="within group (gene to gene)", n_groups=len(work),
                     variance=float(fit.scale)))
    out = pd.DataFrame(rows)
    out["share"] = out["variance"] / out["variance"].sum()
    out["mean"] = float(fit.fe_params.iloc[0])
    return out


def group_means(df: pd.DataFrame, value: str, level: str,
                min_rows: int = 30) -> pd.DataFrame:
    """Per-group mean with a standard error, for groups with enough rows."""
    grouped = df.dropna(subset=[value, level]).groupby(level)[value]
    out = grouped.agg(n="size", mean="mean", sd="std").reset_index()
    out = out[out["n"] >= min_rows].copy()
    out["se"] = out["sd"] / np.sqrt(out["n"])
    out["ci_low"] = out["mean"] - 1.96 * out["se"]
    out["ci_high"] = out["mean"] + 1.96 * out["se"]
    return out.sort_values("mean", ignore_index=True)
