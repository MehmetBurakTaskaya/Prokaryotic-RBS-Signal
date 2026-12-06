"""Collapsing repeated sequences and weighting by lineage.

The 300-sequence set contains 73 rows that share a window with another row --
24% of the data.  One *gapA* window appears 34 times, once for each of 34
Enterobacteriaceae species, and for every k-mer length from 6 to 33 it is that
one window which supplies most of v1's "most frequent subsequence".  Counting
those 34 rows as 34 independent observations is pseudoreplication: they are one
observation about one clade, repeated.

Two corrections are offered, and every result is reported under all three
regimes so the reader can see how much of an effect survives:

``raw``
    every row counts once, as in v1;
``dereplicated``
    identical windows collapse to a single row;
``one_per_genus``
    one window per gene and genus.  Collapsing only *identical* windows is not
    enough: 12 of the 50 gapA rows survive it and they are still the same
    enterobacterial window with a base or two changed, so the k-mers inside it
    stay at the top of the enrichment table.  Keeping one window per genus
    removes clade over-representation whether or not the copies are exact.
``weighted``
    every row carries weight 1/n, where n is the number of rows from its genus,
    so each genus contributes one unit in total.  Unlike the regimes above this
    keeps every window, and the weights enter both the observed count and the
    null, so a k-mer has to be carried by several genera to look enriched.
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def genus(species: pd.Series) -> pd.Series:
    return species.str.split().str[0]


def collapse_identical(df: pd.DataFrame, on: str = "window") -> pd.DataFrame:
    """One row per distinct window, recording what was collapsed into it."""
    grouped = (df.groupby(on, sort=False)
                 .agg(n_rows=(on, "size"),
                      gene_names=("gene", lambda s: ",".join(sorted(set(s)))),
                      species=("species", lambda s: ",".join(sorted(set(s)))),
                      n_species=("species", "nunique"),
                      gene=("gene", "first"),
                      gene_id=("gene_id", "first"))
                 .reset_index())
    return grouped


def genus_weights(df: pd.DataFrame) -> np.ndarray:
    g = df["genus"] if "genus" in df.columns else genus(df["species"])
    counts = g.map(g.value_counts())
    return (1.0 / counts).to_numpy(dtype=float)


def regimes(df: pd.DataFrame) -> dict[str, tuple[list[str], np.ndarray]]:
    """Return ``{name: (windows, weights)}`` for the three counting regimes."""
    if "genus" not in df.columns:
        df = df.assign(genus=genus(df["species"]))
    derep = df.drop_duplicates("window")
    per_genus = df.drop_duplicates(["gene", "genus"])
    return {
        "raw": (df["window"].tolist(), np.ones(len(df), dtype=float)),
        "dereplicated": (derep["window"].tolist(), np.ones(len(derep), dtype=float)),
        "one_per_genus": (per_genus["window"].tolist(),
                          np.ones(len(per_genus), dtype=float)),
        "weighted": (df["window"].tolist(), genus_weights(df)),
    }


LEVELS = {"genus": "genera", "family": "families",
          "order": "orders", "phylum": "phyla"}


def clade_breadth(df: pd.DataFrame, kmer: str, level: str = "order") -> int:
    """How many distinct clades at ``level`` carry a k-mer.

    This is the statistic pseudoreplication cannot inflate: 34 copies of one
    enterobacterial window are one family and one order however they are
    counted.  It is also what separates the two kinds of k-mer in this dataset.
    The k-mers that top the frequency table sit in a single order; the canonical
    Shine--Dalgarno motif GGAGG is less frequent but spread over sixteen.
    """
    return int(_carriers(df, kmer)[level].nunique())


def _carriers(df: pd.DataFrame, kmer: str) -> pd.DataFrame:
    if "genus" not in df.columns:
        df = df.assign(genus=genus(df["species"]))
    return df[df["window"].str.contains(kmer, regex=False)]


def breadth_table(df: pd.DataFrame, kmers: list[str]) -> pd.DataFrame:
    """Rows, genera, families, orders and phyla carrying each k-mer."""
    rows = []
    for kmer in kmers:
        carriers = _carriers(df, kmer)
        row = dict(kmer=kmer, rows=len(carriers))
        for level, plural in LEVELS.items():
            row[plural] = int(carriers[level].nunique())
        rows.append(row)
    return pd.DataFrame(rows)


def family_breadth(df: pd.DataFrame, kmer: str) -> int:
    """Kept for the tests and for callers that want families specifically."""
    return clade_breadth(df, kmer, "family")
