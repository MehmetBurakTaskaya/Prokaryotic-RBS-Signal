#!/usr/bin/env python3
"""Is there k-mer-level signal in the upstream window at all?

The same two questions are asked under the three counting regimes of
:mod:`hkupstream.dereplicate`, so that the reader can see how much of an answer
survives dereplication and lineage weighting:

1. v1's maximum-count statistic against the same maximum under a
   dinucleotide-preserving null.  A large count means nothing on its own; it
   has to beat the largest count a composition-matched shuffle produces.
2. Per-k-mer enrichment: how many windows contain each k-mer, against the null,
   with Benjamini--Hochberg control across all k-mers of that length.

    python3 scripts/analyse_enrichment.py [--n-null 1000]
"""
from __future__ import annotations

import argparse
import pathlib
import sys

import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from hkupstream import SEED                                   # noqa: E402
from hkupstream.dereplicate import breadth_table, clade_breadth, regimes  # noqa: E402
from hkupstream.kmers import (enrichment_from_null,           # noqa: E402
                              max_statistic_from_null, null_pass)

ROOT = pathlib.Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-null", type=int, default=1000)
    ap.add_argument("--null", default="dinucleotide",
                    choices=["dinucleotide", "mononucleotide", "column"])
    ap.add_argument("--lengths", type=int, nargs="+", default=[4, 5, 6])
    args = ap.parse_args()

    df = pd.read_csv(ROOT / "data" / "processed" / "windows.csv")
    survey = df[df["set"].isin(["survey", "both"])].copy()
    print(f"{len(survey)} survey windows, {survey['species'].nunique()} species, "
          f"{survey['genus'].nunique()} genera")

    by_regime = regimes(survey)
    RESULTS.mkdir(parents=True, exist_ok=True)

    ks = sorted(set(range(3, 11)) | set(args.lengths))
    null_draws = {}
    for name, (windows, weights) in by_regime.items():
        print(f"  {args.n_null} {args.null} shuffles for the {name} regime "
              f"({len(windows)} windows)")
        use = weights if name == "weighted" else None
        null_draws[name] = null_pass(windows, ks, args.null, args.n_null, SEED,
                                     weights=use)

    max_rows = []
    for name, (windows, _) in by_regime.items():
        if name == "weighted":
            continue      # the maximum count is unweighted by construction
        _, maxima = null_draws[name]
        for k in range(3, 11):
            row = max_statistic_from_null(windows, k, maxima[k])
            row["regime"] = name
            row["n_windows"] = len(windows)
            max_rows.append(row)
    max_table = pd.DataFrame(max_rows)[
        ["regime", "n_windows", "k", "observed_max", "null_max_mean",
         "null_max_p95", "p"]]
    max_table.to_csv(RESULTS / "max_statistic.csv", index=False)
    print("\nv1's maximum-count statistic, by regime "
          f"({args.null} null, {args.n_null} shuffles):")
    print(max_table.pivot(index="k", columns="regime",
                          values="p").round(4).to_string())

    enrich_frames = []
    for name, (windows, weights) in by_regime.items():
        presence, _ = null_draws[name]
        use = weights if name == "weighted" else None
        for k in args.lengths:
            table = enrichment_from_null(windows, k, presence[k], weights=use)
            table["regime"], table["k"] = name, k
            for level in ("family", "order", "phylum"):
                table[f"{level}_carrying"] = table["kmer"].map(
                    lambda m, lv=level: clade_breadth(survey, m, lv))
            enrich_frames.append(table)
    enriched = pd.concat(enrich_frames, ignore_index=True)
    enriched.to_csv(RESULTS / "kmer_enrichment.csv", index=False)

    print("\nwords passing BH q < 0.05, by regime and length:")
    counts = (enriched[enriched["q"] < 0.05]
              .groupby(["regime", "k"]).size().rename("n_significant"))
    tested = enriched.groupby(["regime", "k"]).size().rename("n_tested")
    print(pd.concat([tested, counts], axis=1).fillna(0).astype(int).to_string())

    print("\nthe five most enriched 6-mers in each regime, with how many "
          "orders and phyla carry them:")
    for name in by_regime:
        top = (enriched[(enriched.regime == name) & (enriched.k == 6)]
               .nlargest(5, "ratio"))
        shown = top[["kmer", "observed", "null_mean", "ratio", "q",
                     "order_carrying", "phylum_carrying"]].round(3)
        print(f"  {name}:")
        print("    " + shown.to_string(index=False).replace("\n", "\n    "))
    # Frequency and phylogenetic breadth rank the k-mers differently, and that
    # difference is the result: the k-mers at the top of the frequency table are
    # confined to one order, while the canonical Shine--Dalgarno k-mer is spread
    # across the tree.  Both rankings go in one table so the figure can show it.
    candidates = sorted(set(enriched[enriched.k == 6]["kmer"]) |
                        {"GGAGG", "AGGAGG", "GGAGGT", "AAGGAG"})
    breadth = breadth_table(survey, [m for m in candidates if len(m) == 6])
    freq = (enriched[(enriched.regime == "one_per_genus") & (enriched.k == 6)]
            [["kmer", "observed", "null_mean", "ratio", "q"]])
    breadth = breadth.merge(freq, on="kmer", how="left")
    breadth["is_canonical_sd"] = breadth["kmer"].isin(
        ["GGAGG", "AGGAGG", "GGAGGT", "AAGGAG", "GGAGGA", "AGGAGA"])
    breadth.sort_values("orders", ascending=False, ignore_index=True) \
           .to_csv(RESULTS / "kmer_breadth.csv", index=False)
    print("\nthe k-mers carried by the most orders:")
    print(breadth.nlargest(8, "orders")[
        ["kmer", "rows", "genera", "families", "orders", "phyla", "ratio"]]
        .round(2).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
