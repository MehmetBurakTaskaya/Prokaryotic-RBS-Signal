"""Reproducing v1's statistics, and decomposing them.

This module exists so that the comparison in the README is not an assertion:
every number in the "what changed" table comes from running v1's own procedure
on v1's own data here, beside the corrected one.
"""
from __future__ import annotations

from collections import Counter

import pandas as pd

V1_CANONICAL = ["AGGAGG", "GGAGG", "GGGAGG", "AGGA", "AGG"]
V1_SELECTED = ["AAGGA", "GGAA", "AATG", "AGGA", "GGAG", "TGAGG"]


def v1_top_kmers(sequences: list[str], max_k: int = 33) -> pd.DataFrame:
    """v1's "most seen partial": overlapping occurrences, all windows pooled."""
    rows = []
    for k in range(1, max_k + 1):
        counts = Counter()
        for s in sequences:
            for i in range(len(s) - k + 1):
                counts[s[i:i + k]] += 1
        kmer, n = counts.most_common(1)[0]
        rows.append(dict(k=k, top_kmer=kmer, v1_times_seen=n,
                         n_sequences_containing=sum(1 for s in sequences if kmer in s)))
    return pd.DataFrame(rows)


def attribute_to_duplicates(table: pd.DataFrame, sequences: list[str]) -> pd.DataFrame:
    """How much of each top k-mer's count comes from the most repeated window."""
    repeated, n_repeat = Counter(sequences).most_common(1)[0]
    out = table.copy()
    out["n_identical_copies_of_that_window"] = n_repeat
    contribution = []
    for kmer in out["top_kmer"]:
        k = len(kmer)
        hits = sum(1 for i in range(len(repeated) - k + 1) if repeated[i:i + k] == kmer)
        contribution.append(hits * n_repeat)
    out["occurrences_from_the_repeat"] = contribution
    out["share_from_the_repeat"] = (out["occurrences_from_the_repeat"]
                                    / out["v1_times_seen"]).round(3)
    return out


def v1_rbs_call(sequence: str, motifs: list[str]) -> tuple[str, int]:
    """v1's rule: the first occurrence of any listed motif, smallest index wins."""
    best_loc, best_motif = -1, ""
    for motif in motifs:
        loc = sequence.find(motif)
        if loc != -1 and (best_loc == -1 or loc < best_loc):
            best_loc, best_motif = loc, motif
    return best_motif, best_loc


def v1_rbs_table(sequences: list[str], motifs: list[str], codon_nt: int = 3) -> pd.DataFrame:
    calls = [v1_rbs_call(s, motifs) for s in sequences]
    df = pd.DataFrame(calls, columns=["motif", "index_in_window"])
    window_len = len(sequences[0]) - codon_nt
    df["nt_upstream_of_start_codon"] = window_len - df["index_in_window"]
    df.loc[df["index_in_window"] < 0, "nt_upstream_of_start_codon"] = pd.NA
    df["in_sd_band_5_13"] = df["nt_upstream_of_start_codon"].between(5, 13)
    df["motif_is_the_start_codon"] = (df["index_in_window"] == window_len - 1) & \
                                     (df["motif"].str.endswith("TG"))
    return df


def nested_misassignment(sequences: list[str], motifs: list[str] = None) -> int:
    """Windows reported as a short motif although a longer listed one is present."""
    motifs = motifs or V1_CANONICAL
    longer = [m for m in motifs if len(m) >= 5]
    shorter = [m for m in motifs if len(m) < 5]
    n = 0
    for s in sequences:
        motif, _ = v1_rbs_call(s, motifs)
        if motif in shorter and any(l in s for l in longer):
            n += 1
    return n
