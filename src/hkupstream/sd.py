"""Shine--Dalgarno strength, scored by duplex energy rather than by literal motif matching.

v1 searched each window for a list of literal motifs.  Three things go wrong
with that:

1. The list is nested.  ``AGG`` is a substring of ``AGGA``, ``GGAGG``,
   ``AGGAGG`` and ``GGGAGG``, so the counts of its members are not comparable
   and the bar chart of "motif frequency" cannot be read.
2. The winner is the match with the *smallest* index, that is the one furthest
   from the start codon.  A Shine--Dalgarno element sits roughly 5--13 nt 5' of
   the codon, so the rule systematically prefers the wrong end of the window.
   In the v1 output, 9 windows are reported as ``AGG`` or ``AGGA`` although a
   longer canonical motif is present further in.
3. ``find`` returns the first occurrence only, so a stronger match later in the
   window is never seen.

What a ribosome actually responds to is how well the message can pair with the
3' tail of the 16S rRNA, the anti-Shine--Dalgarno.  This module scores that
directly: for every contiguous Watson--Crick helix between the window and the
anti-SD tail it computes a nearest-neighbour free energy, and keeps the most
stable one together with its distance from the start codon.

Nearest-neighbour stacking parameters are the Turner 2004 RNA values
(kcal/mol, 37 degrees C); only Watson--Crick pairs are allowed, which is the
standard contiguous-duplex approximation and is stated as a limitation in the
README.  Wobble pairs, bulges and loops are not modelled.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

# 3' end of E. coli 16S rRNA, written 5'->3' as it appears in the rRNA; its
# anti-Shine--Dalgarno core is CCUCCU.
ANTI_SD_5TO3 = "GAUCACCUCCUUA"
# Pairing is antiparallel, so the partner of a window read 5'->3' must be read
# 3'->5'.  Indexing this string left to right therefore walks the tail in the
# direction the duplex needs; reading the 5'->3' form instead silently loses the
# full six-base-pair helix, because CCUCC happens to be its own reverse while
# CCUCCU is not.
ANTI_SD = ANTI_SD_5TO3[::-1]

INIT = 4.09          # helix initiation
AU_END = 0.45        # terminal AU penalty, applied per AU/UA helix end
STACK = {
    "AA/UU": -0.93, "AU/UA": -1.10, "UA/AU": -1.33, "CU/GA": -2.08,
    "CA/GU": -2.11, "GU/CA": -2.24, "GA/CU": -2.35, "CG/GC": -2.36,
    "GG/CC": -3.26, "GC/CG": -3.42,
}
PAIRS = {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G")}


def _stack_energy(x1: str, x2: str, y1: str, y2: str) -> float:
    """Energy of stacking 5'-x1 x2-3' on 3'-y1 y2-5'."""
    key = f"{x1}{x2}/{y1}{y2}"
    if key in STACK:
        return STACK[key]
    rev = f"{y2}{y1}/{x2}{x1}"      # the same stack read from the other strand
    return STACK.get(rev, 0.0)


def duplex_energy(top: str, bottom: str) -> float:
    """Free energy of a fully paired helix: ``top`` 5'->3' against ``bottom`` 3'->5'."""
    if len(top) < 2:
        return 0.0
    dg = INIT
    for i in range(len(top) - 1):
        dg += _stack_energy(top[i], top[i + 1], bottom[i], bottom[i + 1])
    for end in ((top[0], bottom[0]), (top[-1], bottom[-1])):
        if end in {("A", "U"), ("U", "A")}:
            dg += AU_END
    return dg


def to_rna(dna: str) -> str:
    return dna.upper().replace("T", "U")


def best_duplex(window: str, anti_sd: str = ANTI_SD, min_helix: int = 4):
    """Most stable contiguous helix between a DNA window and the anti-SD tail.

    Returns ``(dg, offset_from_codon, paired_window_subsequence)``.  The offset
    is the distance in nt from the 3' end of the helix to the start codon, so a
    canonical Shine--Dalgarno gives an offset of roughly 5 to 13.
    """
    rna = to_rna(window)
    asd = anti_sd.upper().replace("T", "U")
    n, m = len(rna), len(asd)
    best = (0.0, None, "")
    for i in range(n):
        for j in range(m):
            length = 0
            while (i + length < n and j + length < m
                   and (rna[i + length], asd[j + length]) in PAIRS):
                length += 1
            if length < min_helix:
                continue
            for L in range(min_helix, length + 1):
                top = rna[i:i + L]
                bottom = asd[j:j + L]
                dg = duplex_energy(top, bottom)
                if dg < best[0]:
                    # distance from the helix's 3' end to the start codon
                    best = (dg, len(window) - (i + L), window[i:i + L])
    return best


def score_windows(df: pd.DataFrame, anti_sd: str = ANTI_SD,
                  min_helix: int = 4) -> pd.DataFrame:
    out = df.copy()
    scored = [best_duplex(w, anti_sd, min_helix) for w in out["window"]]
    out["sd_dg"] = [s[0] for s in scored]
    out["sd_offset"] = [s[1] for s in scored]
    out["sd_pairing"] = [s[2] for s in scored]
    out["sd_in_band"] = out["sd_offset"].between(5, 13)
    return out


def offset_profile(offsets: np.ndarray, upstream: int) -> np.ndarray:
    """Counts of helices ending at each distance from the start codon, 1..upstream."""
    bins = np.arange(1, upstream + 2)
    counts, _ = np.histogram(offsets[~pd.isna(offsets)], bins=bins)
    return counts
