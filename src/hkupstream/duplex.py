"""Shine--Dalgarno strength from ViennaRNA, with the mRNA's own structure in it.

:mod:`hkupstream.sd` scores pairing with a hand-written nearest-neighbour model
over contiguous Watson--Crick helices.  That was enough to rank windows, but it
has two limits that matter: no wobble pairs, bulges or loops, and no account of
whether the Shine--Dalgarno region is free to pair at all.  The second is not a
detail.  A strong Shine--Dalgarno sequence folded inside a hairpin is not a
strong ribosome binding site, and the effect is measurable in reporter
experiments (Osterman et al. 2013).

So the score here has two parts, both from ViennaRNA:

``dg_duplex``
    the free energy of the best duplex between the window and the 3' tail of
    the 16S rRNA, from ``RNA.duplexfold``;
``dg_opening``
    the cost of keeping the paired region single-stranded in the mRNA's own
    fold, computed over a longer context around the start codon by folding it
    once freely and once with that region forced unpaired;
``dg_total``
    their sum, which is the quantity a ribosome would care about: a duplex is
    only worth what is left after paying to open the site.

``dg_opening`` is zero when the region is already unpaired in the MFE
structure, and positive otherwise, so ``dg_total`` is never more favourable
than ``dg_duplex``.
"""
from __future__ import annotations

import pandas as pd

try:
    import RNA
except ImportError:                                  # pragma: no cover
    RNA = None

ANTI_SD = "ACCUCCUUA"      # 3' tail of E. coli 16S rRNA, 5'->3'
SD_BAND = (5, 13)          # nt between the helix and the start codon


def _require_rna():
    if RNA is None:                                  # pragma: no cover
        raise RuntimeError("ViennaRNA is not installed: pip install ViennaRNA")


def best_duplex(window: str, anti_sd: str = ANTI_SD):
    """Best duplex between a DNA window and the anti-Shine--Dalgarno tail.

    Returns ``(dg, offset, last_paired_position)``.  ``offset`` is the number of
    nucleotides between the 3' end of the helix and the start codon, so a
    canonical Shine--Dalgarno gives roughly 5 to 13.
    """
    _require_rna()
    duplex = RNA.duplexfold(window.replace("T", "U"), anti_sd)
    if duplex.energy >= 0:
        return 0.0, None, None
    last = duplex.i                    # 1-based position in the window
    return float(duplex.energy), len(window) - last, int(last)


def opening_energy(context: str, start: int, end: int) -> float:
    """Energy needed to keep ``context[start:end]`` unpaired, 0-based half-open."""
    _require_rna()
    rna = context.replace("T", "U")
    free = RNA.fold_compound(rna)
    _, mfe = free.mfe()
    forced = RNA.fold_compound(rna)
    for position in range(start + 1, end + 1):       # ViennaRNA is 1-based
        forced.hc_add_up(position)
    _, constrained = forced.mfe()
    return float(constrained - mfe)


def score_row(window: str, context: str | None, upstream: int,
              context_upstream: int, anti_sd: str = ANTI_SD) -> dict:
    dg, offset, last = best_duplex(window, anti_sd)
    out = dict(dg_duplex=dg, sd_offset=offset,
               in_sd_band=offset is not None and SD_BAND[0] <= offset <= SD_BAND[1])
    if context is None or last is None:
        out["dg_opening"] = float("nan")
        out["dg_total"] = dg
        return out
    # the helix, mapped from window coordinates into the context
    shift = context_upstream - upstream
    helix_end = shift + last
    helix_start = max(0, helix_end - 9)
    out["dg_opening"] = opening_energy(context, helix_start, helix_end)
    out["dg_total"] = dg + out["dg_opening"]
    return out


def score_frame(df: pd.DataFrame, upstream: int, context_upstream: int,
                anti_sd: str = ANTI_SD) -> pd.DataFrame:
    rows = [score_row(w, c if isinstance(c, str) else None,
                      upstream, context_upstream, anti_sd)
            for w, c in zip(df["window"], df.get("context", [None] * len(df)))]
    return pd.concat([df.reset_index(drop=True),
                      pd.DataFrame(rows)], axis=1)
