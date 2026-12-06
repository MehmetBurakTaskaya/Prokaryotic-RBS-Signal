"""Window definition, anchored on the start codon.

The v1 dataset stored a 33 nt string per gene and described it as the region
"directly upstream" of the gene.  It is not: its last three bases are the
start codon itself (298 of 300 windows end in ATG, GTG or TTG).  Positions in
v1 therefore ran 1..33 with no biological anchor, and the invariant codon sat
inside every motif search.

Here a window is addressed by distance from the start codon: position -1 is
the base immediately 5' of it, -30 the furthest analysed base.  The codon is
kept in the record for provenance and never enters an analysis.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import CODON, UPSTREAM

COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
START_CODONS = {"ATG", "GTG", "TTG", "CTG", "ATT", "ATC"}


def reverse_complement(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def positions(upstream: int = UPSTREAM) -> list[int]:
    """Position labels, 5' to 3': -upstream .. -1."""
    return list(range(-upstream, 0))


def analysis_window(fetched: str, upstream: int = UPSTREAM, codon: int = CODON) -> str:
    """The analysed slice of a fetched sequence: the `upstream` nt before the codon."""
    if codon:
        fetched = fetched[:-codon]
    return fetched[-upstream:]


def start_codon(fetched: str, codon: int = CODON) -> str:
    return fetched[-codon:] if codon else ""


def window_frame(df: pd.DataFrame, upstream: int = UPSTREAM) -> pd.DataFrame:
    """Add the analysis window, its start codon and its GC to a dataset frame."""
    out = df.copy()
    out["window"] = out["fetched"].map(lambda s: analysis_window(s, upstream))
    out["start_codon"] = out["fetched"].map(start_codon)
    out["window_gc"] = out["window"].map(gc_fraction)
    out["flank_gc"] = out["fetched"].map(gc_fraction)
    return out


def gc_fraction(seq: str) -> float:
    seq = seq.upper()
    n = sum(seq.count(b) for b in "ACGT")
    return float("nan") if n == 0 else (seq.count("G") + seq.count("C")) / n


def position_matrix(windows: list[str]) -> np.ndarray:
    """Counts of A, C, G, T (rows) at each position (columns)."""
    arr = np.array([list(w) for w in windows])
    return np.stack([(arr == b).sum(axis=0) for b in "ACGT"])


def information_content(windows: list[str], background: dict[str, float] | None = None):
    """Per-position information content in bits, relative to a background.

    With a uniform background this is the usual sequence-logo height.  With the
    dataset's own base composition as background it answers the question that
    actually matters here: is this position more constrained than the rest of
    the upstream region?
    """
    counts = position_matrix(windows).astype(float)
    freq = counts / counts.sum(axis=0, keepdims=True)
    if background is None:
        bg = np.full((4, 1), 0.25)
    else:
        bg = np.array([[background[b]] for b in "ACGT"], dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        term = freq * np.log2(freq / bg)
    return np.nansum(term, axis=0), freq
