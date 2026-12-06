"""The variance model is checked against data whose structure is known."""
import numpy as np
import pandas as pd
import pytest

from hkupstream.hierarchy import group_means, nested_keys, variance_components

pytest.importorskip("statsmodels")


def synthetic(phylum_sd=2.0, order_sd=1.0, noise_sd=1.0, seed=0, n_phyla=40):
    """Data whose variance at each level is known, with the realised values.

    A variance-components estimator should recover the variance of the effects
    that were actually drawn, not the sigma they were drawn from: from forty
    draws those differ by a third, and testing against sigma would fail a
    correct estimator.
    """
    rng = np.random.default_rng(seed)
    rows, phylum_effects, order_effects = [], [], []
    for p in range(n_phyla):
        pe = rng.normal(0, phylum_sd)
        phylum_effects.append(pe)
        for o in range(6):
            oe = rng.normal(0, order_sd)
            order_effects.append(oe)
            for g in range(25):
                rows.append(dict(phylum=f"p{p}", order=f"o{o}", genus=f"g{g % 5}",
                                 value=pe + oe + rng.normal(0, noise_sd)))
    realised = dict(phylum=float(np.var(phylum_effects, ddof=1)),
                    order=float(np.var(order_effects, ddof=1)))
    return pd.DataFrame(rows), realised


def test_nesting_makes_a_reused_child_name_unique():
    df = pd.DataFrame(dict(phylum=["A", "B"], order=["x", "x"]))
    keys = nested_keys(df, ("phylum", "order"))
    assert keys["order"].nunique() == 2, "same order name under two phyla must not pool"


def test_variance_components_recover_a_known_structure():
    df, realised = synthetic()
    out = variance_components(df, "value", levels=("phylum", "order"))
    got = dict(zip(out["level"], out["variance"]))
    assert got["phylum"] == pytest.approx(realised["phylum"], rel=0.15)
    assert got["order"] == pytest.approx(realised["order"], rel=0.2)
    assert got["within group (gene to gene)"] == pytest.approx(1.0, rel=0.1)
    assert got["phylum"] > got["order"] > 0
    assert out["share"].sum() == pytest.approx(1.0)


def test_a_signal_with_no_group_structure_loads_on_the_residual():
    df, _ = synthetic(phylum_sd=1e-6, order_sd=1e-6, noise_sd=1.0, seed=3, n_phyla=12)
    out = variance_components(df, "value", levels=("phylum", "order"))
    residual = out.loc[out.level.str.startswith("within"), "share"].iloc[0]
    assert residual > 0.9


def test_group_means_drops_small_groups_and_gives_an_interval():
    df, _ = synthetic(n_phyla=12)
    df.loc[df.phylum == "p0", "phylum"] = "tiny"
    df = pd.concat([df[df.phylum != "tiny"], df[df.phylum == "tiny"].head(5)])
    out = group_means(df, "value", "phylum", min_rows=30)
    assert "tiny" not in set(out["phylum"])
    assert (out["ci_low"] < out["mean"]).all() and (out["mean"] < out["ci_high"]).all()
