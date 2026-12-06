"""Building the analysis table, and what it records that v1 did not.

Every row carries where it came from: the gene ID, the RefSeq accession, the
strand, the genomic coordinate of the start codon and the fetched region.  That
is what makes the dataset checkable -- v1 shipped only the 33 nt string, so a
reader could not tell which coordinates it came from or that the last three
bases were the start codon.
"""
from __future__ import annotations

import pandas as pd

from . import CODON, UPSTREAM
from .windows import START_CODONS, window_frame


COLUMNS = ["gene_id", "gene", "species", "taxid", "phylum", "tax_class", "order",
           "family", "genus", "accession", "strand", "start_codon_coord",
           "region_start", "region_stop", "fetched", "window", "start_codon",
           "window_gc", "flank_gc", "genome_gc", "set"]


def build(records: dict, summaries: dict, lineages: dict, membership: dict,
          genome_gc: dict | None = None, upstream: int = UPSTREAM) -> pd.DataFrame:
    rows = []
    for gid, rec in records.items():
        org = summaries[gid]["organism"]
        lin = lineages.get(org["taxid"], {})
        acc = rec["acc"]
        rows.append(dict(
            gene_id=gid, gene=summaries[gid]["name"],
            species=org["scientificname"], taxid=org["taxid"],
            phylum=lin.get("phylum"), tax_class=lin.get("tax_class"),
            order=lin.get("order"), family=lin.get("family"),
            genus=lin.get("genus") or org["scientificname"].split()[0],
            accession=acc, strand=rec["strand"], start_codon_coord=rec["chrstart"],
            region_start=rec["region"][0], region_stop=rec["region"][1],
            fetched=rec["seq"],
            genome_gc=(genome_gc or {}).get(acc.split(".")[0]),
            set=membership.get(gid, "unassigned"),
        ))
    df = pd.DataFrame(rows)
    df = window_frame(df, upstream)
    df["codon_is_start"] = df["start_codon"].isin(START_CODONS)
    return df[COLUMNS + ["codon_is_start"]]


def quality_report(df: pd.DataFrame) -> pd.DataFrame:
    """One row of counts that a reader can check the dataset against."""
    return pd.DataFrame([dict(
        n_rows=len(df),
        n_species=df["species"].nunique(),
        n_genera=df["genus"].nunique(),
        n_phyla=df["phylum"].nunique(),
        n_genes=df["gene"].nunique(),
        window_length=int(df["window"].str.len().mode().iloc[0]),
        rows_whose_codon_is_a_start_codon=int(df["codon_is_start"].sum()),
        distinct_windows=df["window"].nunique(),
        rows_sharing_a_window=int(len(df) - df["window"].nunique()),
        largest_identical_group=int(df["window"].value_counts().iloc[0]),
        genome_gc_known=int(df["genome_gc"].notna().sum()),
        window_gc_min=round(float(df["window_gc"].min()), 3),
        window_gc_max=round(float(df["window_gc"].max()), 3),
    )])
