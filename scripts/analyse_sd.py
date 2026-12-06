#!/usr/bin/env python3
"""Where the Shine--Dalgarno signal is, and whether it is more than composition.

Each window is scored by the most stable contiguous helix it can form with the
3' tail of the 16S rRNA, and the helix's distance from the start codon is kept.
Three things are then asked:

1. Are helices concentrated at the spacing a ribosome needs (about 5-13 nt 5'
   of the codon), rather than spread evenly across the window?
2. Are the helices more stable than a dinucleotide-preserving shuffle of the
   same windows produces?
3. Does either answer survive dereplication and lineage weighting?

Confidence intervals come from a bootstrap over genera, not over sequences,
because sequences from one genus are not independent observations.

    python3 scripts/analyse_sd.py [--n-null 200]
"""
from __future__ import annotations

import argparse
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from hkupstream import SEED, UPSTREAM                     # noqa: E402
from hkupstream.dereplicate import genus_weights          # noqa: E402
from hkupstream.nulls import shuffled_sets                # noqa: E402
from hkupstream.sd import offset_profile, score_windows   # noqa: E402
from hkupstream.stats import cluster_bootstrap, empirical_p  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
BAND = (5, 13)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-null", type=int, default=200)
    args = ap.parse_args()

    df = pd.read_csv(ROOT / "data" / "processed" / "windows.csv")
    survey = df[df["set"].isin(["survey", "both"])].copy()
    scored = score_windows(survey)
    RESULTS.mkdir(parents=True, exist_ok=True)
    scored.drop(columns=["fetched"]).to_csv(RESULTS / "sd_scores.csv", index=False)

    has_helix = scored["sd_dg"] < 0
    print(f"{int(has_helix.sum())}/{len(scored)} windows can form a helix of at "
          f"least 4 bp with the 16S tail")

    rows = []
    for name, subset in (("raw", scored),
                         ("dereplicated", scored.drop_duplicates("window"))):
        band = subset["sd_offset"].between(*BAND)
        mean, lo, hi = cluster_bootstrap(band.to_numpy(dtype=float),
                                         subset["genus"].to_numpy(), seed=SEED)
        rows.append(dict(regime=name, n=len(subset),
                         fraction_in_band=mean, ci_low=lo, ci_high=hi,
                         median_dg=float(subset["sd_dg"].median())))
    weights = genus_weights(scored)
    band = scored["sd_offset"].between(*BAND).to_numpy(dtype=float)
    rows.append(dict(regime="weighted", n=len(scored),
                     fraction_in_band=float(np.average(band, weights=weights)),
                     ci_low=np.nan, ci_high=np.nan,
                     median_dg=float(scored["sd_dg"].median())))
    band_table = pd.DataFrame(rows)
    band_table.to_csv(RESULTS / "sd_band.csv", index=False)
    print(f"\nhelices ending {BAND[0]}-{BAND[1]} nt 5' of the start codon "
          f"(bootstrap over genera):")
    print(band_table.round(3).to_string(index=False))

    # the null: the same windows, dinucleotide-shuffled
    observed_profile = offset_profile(scored["sd_offset"].to_numpy(dtype=float), UPSTREAM)
    observed_band = float(scored["sd_offset"].between(*BAND).mean())
    observed_dg = float(scored["sd_dg"].median())
    null_profiles, null_band, null_dg = [], [], []
    for shuffled in shuffled_sets(scored["window"].tolist(), "dinucleotide",
                                  args.n_null, SEED):
        s = score_windows(pd.DataFrame(dict(window=shuffled)))
        null_profiles.append(offset_profile(s["sd_offset"].to_numpy(dtype=float), UPSTREAM))
        null_band.append(float(s["sd_offset"].between(*BAND).mean()))
        null_dg.append(float(s["sd_dg"].median()))
    null_profiles = np.array(null_profiles)

    profile = pd.DataFrame(dict(
        nt_upstream_of_codon=np.arange(1, UPSTREAM + 1),
        observed=observed_profile,
        null_mean=null_profiles.mean(axis=0),
        null_p05=np.quantile(null_profiles, 0.05, axis=0),
        null_p95=np.quantile(null_profiles, 0.95, axis=0)))
    profile.to_csv(RESULTS / "sd_position_profile.csv", index=False)

    summary = pd.DataFrame([dict(
        statistic="fraction of helices in the 5-13 nt band",
        observed=observed_band, null_mean=float(np.mean(null_band)),
        p=empirical_p(observed_band, np.array(null_band))),
        dict(statistic="median duplex free energy (kcal/mol)",
             observed=observed_dg, null_mean=float(np.mean(null_dg)),
             p=empirical_p(observed_dg, np.array(null_dg), tail="less"))])
    summary.to_csv(RESULTS / "sd_vs_null.csv", index=False)
    print(f"\nagainst a dinucleotide null ({args.n_null} shuffles):")
    print(summary.round(4).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
