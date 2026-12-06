#!/usr/bin/env python3
"""Does the conclusion depend on the duplex model?  Partly, and it is reported.

The first version of this repository scored pairing with a hand-written
nearest-neighbour model over contiguous Watson--Crick helices
(:mod:`hkupstream.sd`).  ViennaRNA (:mod:`hkupstream.duplex`) allows wobble
pairs, bulges and internal loops, and is the standard tool.  Running both on the
same windows against the same null shows that the positional signal holds either
way, but that the restrictive model overstates how large it is: it almost never
finds a helix in shuffled sequence, which flatters the real data.

    python3 scripts/compare_scoring.py
"""
from __future__ import annotations

import argparse
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from hkupstream import SEED, UPSTREAM                 # noqa: E402
from hkupstream import duplex, sd                     # noqa: E402
from hkupstream.nulls import shuffled_sets            # noqa: E402
from hkupstream.stats import empirical_p              # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
BAND = (5, 13)
CONTEXT = 80


def in_band(offsets) -> float:
    return float(np.mean([o is not None and not pd.isna(o) and BAND[0] <= o <= BAND[1]
                          for o in offsets]))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-null", type=int, default=200)
    args = ap.parse_args()

    df = pd.read_csv(ROOT / "data" / "processed" / "windows.csv")
    survey = df[df["set"].isin(["survey", "both"])].copy()
    # dataset 1 carries 150 nt upstream and the codon, so a folding context can
    # be cut from it; it has no downstream sequence, which is noted in the README
    survey["context"] = survey["fetched"].str[-(CONTEXT + 3):]
    windows = survey["window"].tolist()

    hand = sd.score_windows(survey)
    vienna = duplex.score_frame(survey, UPSTREAM, CONTEXT)

    rows = []
    for name, offsets, energies in (
            ("contiguous Watson-Crick (hand-written)",
             hand["sd_offset"], hand["sd_dg"]),
            ("ViennaRNA duplexfold", vienna["sd_offset"], vienna["dg_duplex"])):
        observed_band, observed_dg = in_band(offsets), float(np.median(energies))
        null_band, null_dg = [], []
        for shuffled in shuffled_sets(windows, "dinucleotide", args.n_null, SEED):
            if name.startswith("ViennaRNA"):
                scores = [duplex.best_duplex(w) for w in shuffled]
                null_band.append(in_band([s[1] for s in scores]))
                null_dg.append(float(np.median([s[0] for s in scores])))
            else:
                scored = sd.score_windows(pd.DataFrame(dict(window=shuffled)))
                null_band.append(in_band(scored["sd_offset"]))
                null_dg.append(float(scored["sd_dg"].median()))
        rows.append(dict(
            model=name, observed_in_band=observed_band,
            null_in_band=float(np.mean(null_band)),
            ratio=observed_band / float(np.mean(null_band)),
            p_in_band=empirical_p(observed_band, np.array(null_band)),
            observed_median_dg=observed_dg, null_median_dg=float(np.mean(null_dg)),
            p_dg=empirical_p(observed_dg, np.array(null_dg), tail="less")))
    table = pd.DataFrame(rows)
    table.to_csv(RESULTS / "scoring_comparison.csv", index=False)
    print(table.round(4).to_string(index=False))

    agree = float(np.mean(hand["sd_in_band"].to_numpy()
                          == vienna["in_sd_band"].to_numpy()))
    correlation = float(np.corrcoef(hand["sd_dg"], vienna["dg_duplex"])[0, 1])
    opening = vienna["dg_opening"]
    extra = pd.DataFrame([dict(
        windows=len(survey),
        agreement_on_band_membership=round(agree, 3),
        energy_correlation=round(correlation, 3),
        pct_sites_partly_occluded=round(100 * float((opening > 0.01).mean()), 1),
        median_opening_when_occluded=round(
            float(opening[opening > 0.01].median()), 2))])
    extra.to_csv(RESULTS / "scoring_agreement.csv", index=False)
    print("\n" + extra.T.to_string(header=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
