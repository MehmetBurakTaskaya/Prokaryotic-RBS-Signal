#!/usr/bin/env python3
"""Score the second dataset, and test the predictions written before it existed.

Order of business, and the order matters: the predictions in
``docs/prediction.md`` were committed before this script could run, so what
follows is a test rather than a description.

    python3 scripts/analyse_frame.py
"""
from __future__ import annotations

import argparse
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from hkupstream import SEED, UPSTREAM                        # noqa: E402
from hkupstream.duplex import SD_BAND, score_frame           # noqa: E402
from hkupstream.hierarchy import group_means, variance_components  # noqa: E402
from hkupstream.nulls import shuffled_sets                   # noqa: E402
from hkupstream.sampling import CONTEXT_UPSTREAM             # noqa: E402
from hkupstream.stats import empirical_p                     # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
MIN_ROWS = 150          # a phylum needs this many windows to get its own estimate


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-null", type=int, default=100)
    args = ap.parse_args()
    RESULTS.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(ROOT / "data" / "processed" / "frame_windows.csv")
    print(f"{len(df)} windows, {df['accession'].nunique()} replicons, "
          f"{df['order'].nunique()} orders, {df['phylum'].nunique()} phyla")

    scored = score_frame(df, UPSTREAM, CONTEXT_UPSTREAM)
    scored.to_csv(RESULTS / "frame_scores.csv", index=False)
    pairing = scored["dg_duplex"] < 0
    print(f"windows that can pair with the 16S tail: {int(pairing.sum())}/{len(scored)}")
    print(f"median duplex {scored['dg_duplex'].median():.2f} kcal/mol, "
          f"median opening cost {scored['dg_opening'].median():.2f}, "
          f"median total {scored['dg_total'].median():.2f}")
    print(f"helices in the {SD_BAND[0]}-{SD_BAND[1]} nt band: "
          f"{100 * scored['in_sd_band'].mean():.1f}%")

    # --- the same null as the first dataset, on a subsample for cost
    sample = scored.sample(n=min(4000, len(scored)), random_state=SEED)
    observed_band = float(sample["in_sd_band"].mean())
    observed_dg = float(sample["dg_duplex"].median())
    null_band, null_dg = [], []
    from hkupstream.duplex import best_duplex
    for shuffled in shuffled_sets(sample["window"].tolist(), "dinucleotide",
                                  args.n_null, SEED):
        scores = [best_duplex(w) for w in shuffled]
        offsets = [s[1] for s in scores]
        null_band.append(float(np.mean([o is not None and SD_BAND[0] <= o <= SD_BAND[1]
                                        for o in offsets])))
        null_dg.append(float(np.median([s[0] for s in scores])))
    null_table = pd.DataFrame([
        dict(statistic="fraction of helices in the 5-13 nt band",
             observed=observed_band, null_mean=float(np.mean(null_band)),
             p=empirical_p(observed_band, np.array(null_band))),
        dict(statistic="median duplex free energy (kcal/mol)",
             observed=observed_dg, null_mean=float(np.mean(null_dg)),
             p=empirical_p(observed_dg, np.array(null_dg), tail="less"))])
    null_table.to_csv(RESULTS / "frame_vs_null.csv", index=False)
    print(f"\nagainst a dinucleotide null ({args.n_null} shuffles, "
          f"{len(sample)} windows):")
    print(null_table.round(4).to_string(index=False))

    # --- P1: which taxonomic level the variation sits at
    components = variance_components(scored, "dg_total", levels=("phylum", "order"))
    components.to_csv(RESULTS / "frame_variance_components.csv", index=False)
    print("\nP1 - where the variation in total score sits:")
    print(components.round(3).to_string(index=False))

    # --- P2, P3: per-phylum strength
    by_phylum = group_means(scored, "dg_total", "phylum", min_rows=MIN_ROWS)
    band = (scored.dropna(subset=["phylum"]).groupby("phylum")["in_sd_band"]
            .agg(n="size", in_band="mean").reset_index())
    by_phylum = by_phylum.merge(band[band["n"] >= MIN_ROWS][["phylum", "in_band"]],
                                on="phylum", how="left")
    opening = (scored.dropna(subset=["phylum"]).groupby("phylum")["dg_opening"]
               .median().rename("median_opening").reset_index())
    by_phylum = by_phylum.merge(opening, on="phylum", how="left")
    by_phylum.to_csv(RESULTS / "frame_by_phylum.csv", index=False)
    print(f"\nP2/P3 - phyla with at least {MIN_ROWS} windows, "
          f"strongest pairing first:")
    print(by_phylum[["phylum", "n", "mean", "ci_low", "ci_high", "in_band",
                     "median_opening"]].round(3).to_string(index=False))

    verdicts = []
    def pair(a, b):
        ra = by_phylum[by_phylum.phylum == a]
        rb = by_phylum[by_phylum.phylum == b]
        if ra.empty or rb.empty:
            return None
        return ra.iloc[0], rb.iloc[0]

    pb = pair("Bacteroidota", "Bacillota")
    if pb:
        bacteroid, bacillota = pb
        verdicts.append(dict(
            prediction="P2 Bacteroidota pairs more weakly than Bacillota",
            bacteroidota=round(bacteroid["mean"], 3),
            bacillota=round(bacillota["mean"], 3),
            holds=bool(bacteroid["mean"] > bacillota["mean"]),
            intervals_disjoint=bool(bacteroid["ci_low"] > bacillota["ci_high"])))
        verdicts.append(dict(
            prediction="P4 Bacteroidota sites are more accessible (lower opening cost)",
            bacteroidota=round(bacteroid["median_opening"], 3),
            bacillota=round(bacillota["median_opening"], 3),
            holds=bool(bacteroid["median_opening"] < bacillota["median_opening"]),
            intervals_disjoint=None))
    cy = by_phylum[by_phylum.phylum == "Cyanobacteriota"]
    if not cy.empty:
        median_phylum = by_phylum["mean"].median()
        verdicts.append(dict(
            prediction="P3 Cyanobacteriota sits below the median phylum",
            bacteroidota=round(cy.iloc[0]["mean"], 3),
            bacillota=round(float(median_phylum), 3),
            holds=bool(cy.iloc[0]["mean"] > median_phylum),
            intervals_disjoint=None))
    # the obvious confounder: are the weak phyla simply GC-rich?  Across phyla
    # GC and score do move together, so the contrast that the prediction names
    # is checked again inside GC strata, where composition is held roughly fixed
    gc_by_phylum = scored.groupby("phylum")["window_gc"].mean().rename("gc")
    merged = by_phylum.merge(gc_by_phylum, on="phylum")
    correlation = float(np.corrcoef(merged["gc"], merged["mean"])[0, 1])
    pair_rows = scored[scored["phylum"].isin(["Bacteroidota", "Bacillota"])].copy()
    pair_rows["gc_bin"] = pd.cut(pair_rows["window_gc"], [0, .3, .4, .5, .6, 1.0])
    strat = (pair_rows.groupby(["phylum", "gc_bin"], observed=True)["dg_total"]
             .agg(n="size", median="median").reset_index())
    strat["gc_bin"] = strat["gc_bin"].astype(str)
    strat.to_csv(RESULTS / "frame_gc_stratified.csv", index=False)
    print(f"\nGC check: across phyla, GC and score correlate r = {correlation:+.3f} "
          f"(positive means GC-rich phyla score weaker)")
    print("the predicted contrast, inside GC strata:")
    print(strat.round(2).to_string(index=False))

    if verdicts:
        table = pd.DataFrame(verdicts)
        table.to_csv(RESULTS / "frame_prediction_tests.csv", index=False)
        print("\nverdicts (a weaker site has a LESS negative score):")
        print(table.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
