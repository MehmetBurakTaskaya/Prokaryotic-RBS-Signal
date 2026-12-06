#!/usr/bin/env python3
"""How much of a purine-rich motif's frequency is just the genome's GC content.

Genome GC across these 212 species runs from 0.27 to 0.73.  A k-mer such as
GGAGG is more likely to appear in a GC-rich genome whatever the ribosome does,
so a count of motif-bearing windows conflates two things.  Two separations are
made here.

First, motif presence is regressed on genome GC, which gives the odds ratio per
ten GC points: a steep slope means the k-mer tracks composition.

Second, enrichment is recomputed inside GC quartiles against a null shuffled
within the same quartile, so each window is compared with sequences of its own
composition rather than with the dataset mean.

    python3 scripts/analyse_gc.py
"""
from __future__ import annotations

import argparse
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from hkupstream import SEED                                 # noqa: E402
from hkupstream.gc import gc_strata, motif_vs_gc            # noqa: E402
from hkupstream.kmers import enrichment_from_null, null_pass  # noqa: E402
from hkupstream.sd import score_windows                     # noqa: E402
from hkupstream.stats import cluster_bootstrap              # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
WORDS = ["AGGAGG", "GGAGG", "AGGA", "GGAG", "AAGGA", "TGAGG", "AATG"]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-null", type=int, default=500)
    args = ap.parse_args()

    df = pd.read_csv(ROOT / "data" / "processed" / "windows.csv")
    survey = df[df["set"].isin(["survey", "both"])].drop_duplicates("window").copy()
    print(f"{len(survey)} distinct survey windows; genome GC "
          f"{survey['genome_gc'].min():.2f}-{survey['genome_gc'].max():.2f}")
    RESULTS.mkdir(parents=True, exist_ok=True)

    rows = [motif_vs_gc(survey, w) for w in WORDS]
    gc_table = pd.DataFrame(rows)
    gc_table.to_csv(RESULTS / "gc_motif_model.csv", index=False)
    print("\nmotif presence against genome GC (logistic regression):")
    print(gc_table[["motif", "n", "fraction_present", "slope", "slope_se", "z",
                    "odds_ratio_per_10pct_gc"]].round(3).to_string(index=False))

    # the Shine--Dalgarno duplex energy against GC, with a bootstrap over genera
    scored = score_windows(survey)
    scored["gc_quartile"] = gc_strata(scored["genome_gc"].to_numpy())
    band_rows = []
    for q, sub in scored.groupby("gc_quartile"):
        frac, lo, hi = cluster_bootstrap(sub["sd_offset"].between(5, 13)
                                         .to_numpy(dtype=float),
                                         sub["genus"].to_numpy(), seed=SEED)
        band_rows.append(dict(gc_quartile=int(q), n=len(sub),
                              genome_gc_mean=float(sub["genome_gc"].mean()),
                              fraction_in_sd_band=frac, ci_low=lo, ci_high=hi,
                              median_sd_dg=float(sub["sd_dg"].median())))
    band = pd.DataFrame(band_rows)
    band.to_csv(RESULTS / "gc_quartile_sd.csv", index=False)
    print("\nShine--Dalgarno signal within GC quartiles:")
    print(band.round(3).to_string(index=False))

    strata_frames = []
    for q, sub in scored.groupby("gc_quartile"):
        windows = sub["window"].tolist()
        presence, _ = null_pass(windows, [6], "dinucleotide", args.n_null, SEED)
        table = enrichment_from_null(windows, 6, presence[6], min_sequences=3)
        table["gc_quartile"] = int(q)
        table["n_windows"] = len(windows)
        strata_frames.append(table)
    strata = pd.concat(strata_frames, ignore_index=True)
    strata.to_csv(RESULTS / "gc_stratified_enrichment.csv", index=False)
    print("\n6-mers passing BH q < 0.05 within their own GC quartile:")
    sig = strata[strata["q"] < 0.05]
    if len(sig):
        print(sig.groupby("gc_quartile").size().rename("n_significant").to_string())
        print("\n  most enriched k-mer in each quartile:")
        print(sig.loc[sig.groupby("gc_quartile")["ratio"].idxmax(),
                      ["gc_quartile", "kmer", "observed", "null_mean", "ratio", "q"]]
              .round(3).to_string(index=False))
    else:
        print("  none")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
