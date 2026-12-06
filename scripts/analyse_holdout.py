#!/usr/bin/env python3
"""A held-out test that is actually held out.

Every *Escherichia* row leaves the discovery set.  K-mers are then chosen on the
discovery set alone, by enrichment against a dinucleotide null, and only
afterwards applied to the 45 E. coli genes, scored against two negative
controls: the same windows dinucleotide-shuffled, and the 30 nt at the far end
of the same fetch.

    python3 scripts/analyse_holdout.py
"""
from __future__ import annotations

import argparse
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from hkupstream import SEED                              # noqa: E402
from hkupstream.holdout import compare, drop_lineage, roc  # noqa: E402
from hkupstream.kmers import enrichment                  # noqa: E402
from hkupstream.nulls import dinucleotide_shuffle        # noqa: E402
from hkupstream.sd import score_windows                  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-null", type=int, default=500)
    ap.add_argument("--top", type=int, default=5)
    args = ap.parse_args()

    df = pd.read_csv(ROOT / "data" / "processed" / "windows.csv")
    survey = df[df["set"].isin(["survey", "both"])].copy()
    discovery = drop_lineage(survey, "Escherichia").drop_duplicates("window")
    test = df[df["set"].isin(["ecoli", "both"])].copy()
    print(f"discovery: {len(discovery)} windows after dropping Escherichia and "
          f"collapsing identical windows ({len(survey) - len(discovery)} rows removed)")
    print(f"test: {len(test)} Escherichia coli windows")

    chosen = enrichment(discovery["window"].tolist(), 6, "dinucleotide",
                        args.n_null, SEED).nlargest(args.top, "ratio")
    print("\nwords chosen on the discovery set only:")
    print(chosen[["kmer", "observed", "null_mean", "ratio", "q"]].round(3)
          .to_string(index=False))
    chosen.to_csv(RESULTS / "holdout_chosen_words.csv", index=False)

    rng = np.random.default_rng(SEED)
    controls = {
        "shuffled": [dinucleotide_shuffle(w, rng) for w in test["window"]],
        # the far end of the same fetch: 121-150 nt 5' of the start codon
        "far_upstream": [f[:30] for f in test["fetched"]],
    }

    rows = []
    for kmer in chosen["kmer"]:
        real = test["window"].str.contains(kmer, regex=False).mean()
        found_in_discovery = discovery["window"].str.contains(kmer, regex=False).mean()
        for name, windows in controls.items():
            ctrl = float(np.mean([kmer in w for w in windows]))
            rows.append(dict(kmer=kmer, control=name,
                             fraction_in_discovery=float(found_in_discovery),
                             fraction_in_ecoli=float(real),
                             fraction_in_control=ctrl,
                             difference=float(real) - ctrl))
    kmer_table = pd.DataFrame(rows)
    kmer_table.to_csv(RESULTS / "holdout_kmers.csv", index=False)
    print("\nchosen k-mers in E. coli against the controls:")
    print(kmer_table.round(3).to_string(index=False))

    scored_real = score_windows(test)
    comparisons = []
    for name, windows in controls.items():
        scored_ctrl = score_windows(pd.DataFrame(dict(window=windows)))
        out = compare(scored_real["sd_dg"].to_numpy(), scored_ctrl["sd_dg"].to_numpy(),
                      seed=SEED)
        out["control"] = name
        comparisons.append(out)
    sd_table = pd.DataFrame(comparisons)[
        ["control", "median_real", "median_control", "auc", "p"]]
    sd_table.to_csv(RESULTS / "holdout_sd.csv", index=False)
    print("\n16S duplex energy of real E. coli windows against the controls "
          "(AUC above 0.5 means the real windows pair better):")
    print(sd_table.round(4).to_string(index=False))

    pooled = np.concatenate([scored_real["sd_dg"].to_numpy(),
                             score_windows(pd.DataFrame(dict(
                                 window=controls["shuffled"])))["sd_dg"].to_numpy()])
    labels = np.concatenate([np.ones(len(scored_real)),
                             np.zeros(len(controls["shuffled"]))])
    fpr, tpr, auc = roc(pooled, labels)
    pd.DataFrame(dict(fpr=fpr, tpr=tpr)).to_csv(RESULTS / "holdout_roc.csv", index=False)
    print(f"\nROC curve written, AUC {auc:.3f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
