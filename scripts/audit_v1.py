#!/usr/bin/env python3
"""Run v1's own procedures on v1's own data, and decompose what they produce.

Three tables come out:

``v1_audit_kmer.csv``
    v1's "most frequent subsequence" for every length, beside how much of each
    count comes from the single most repeated window.
``v1_audit_rbs.csv``
    v1's two motif searches, with the distance of each call from the start
    codon and how many calls are the start codon itself.
``v1_audit_maxstat.csv``
    v1's maximum-count statistic against the same maximum under a
    dinucleotide-preserving null, which is what says whether a large count
    means anything.

    python3 scripts/audit_v1.py
"""
from __future__ import annotations

import pathlib
import sys

import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from hkupstream import SEED                                        # noqa: E402
from hkupstream.audit import (V1_CANONICAL, V1_SELECTED,           # noqa: E402
                              attribute_to_duplicates, nested_misassignment,
                              v1_rbs_table, v1_top_kmers)
from hkupstream.kmers import max_statistic_vs_null                 # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
N_NULL = 200


def main() -> int:
    v1 = pd.read_excel(ROOT / "data" / "raw" / "v1_sequences.xlsx")
    sequences = v1["Pre-Sequence"].tolist()
    RESULTS.mkdir(parents=True, exist_ok=True)

    kmer = attribute_to_duplicates(v1_top_kmers(sequences), sequences)
    kmer.to_csv(RESULTS / "v1_audit_kmer.csv", index=False)
    long_words = kmer[kmer.k >= 6]
    print("v1's most frequent subsequence, lengths 6 and up:")
    print(f"  the single most repeated window supplies a mean of "
          f"{long_words['share_from_the_repeat'].mean():.0%} of its count "
          f"(range {long_words['share_from_the_repeat'].min():.0%}"
          f"-{long_words['share_from_the_repeat'].max():.0%})")
    print(f"  that window appears {int(kmer['n_identical_copies_of_that_window'].iloc[0])} "
          f"times in the 300 rows")

    rows = []
    for label, motifs in (("canonical", V1_CANONICAL), ("selected", V1_SELECTED)):
        table = v1_rbs_table(sequences, motifs)
        found = table[table["motif"] != ""]
        rows.append(dict(
            motif_set=label, n_sequences=len(table),
            n_with_no_motif=int((table["motif"] == "").sum()),
            median_nt_upstream_of_codon=float(found["nt_upstream_of_start_codon"].median()),
            n_in_sd_band_5_13=int(table["in_sd_band_5_13"].sum()),
            pct_in_sd_band=round(100 * float(table["in_sd_band_5_13"].sum()) / len(found), 1),
            n_calls_that_are_the_start_codon=int(table["motif_is_the_start_codon"].sum()),
            n_short_call_despite_longer_motif=nested_misassignment(sequences, motifs),
        ))
    rbs = pd.DataFrame(rows)
    rbs.to_csv(RESULTS / "v1_audit_rbs.csv", index=False)
    print("\nv1's motif search:")
    print(rbs.to_string(index=False))

    print(f"\nv1's maximum-count statistic against a dinucleotide null "
          f"({N_NULL} shuffles):")
    maxstat = pd.DataFrame([max_statistic_vs_null(sequences, k, "dinucleotide",
                                                  N_NULL, SEED)
                            for k in (3, 4, 5, 6, 8, 10)])
    maxstat.to_csv(RESULTS / "v1_audit_maxstat.csv", index=False)
    print(maxstat.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
