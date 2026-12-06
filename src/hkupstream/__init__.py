"""Upstream regions of bacterial housekeeping genes: a corrected reanalysis.

The package is deliberately small and explicit.  Every analysis step that makes
a claim has a null model behind it, and every count is reported per sequence
rather than per overlapping occurrence.
"""
__version__ = "2.0.0"

UPSTREAM = 30          # nt analysed immediately 5' of the start codon
CODON = 3              # nt of the start codon kept for provenance, never analysed
FETCH_UPSTREAM = 150   # nt fetched, so that flanking GC can be measured
SEED = 20231           # every stochastic step takes this seed
