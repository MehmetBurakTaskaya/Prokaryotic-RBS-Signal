#!/usr/bin/env python3
"""Assemble the analysis table and check it against the v1 spreadsheets.

The check is the point of this script.  If the refetched 33 nt (30 upstream plus
the start codon) equals the v1 string base for base, then v1's sequence
extraction was correct and the window problem was only that its last three bases
were the start codon and nobody said so.  Any row that disagrees is reported.

    python3 scripts/build_dataset.py
"""
from __future__ import annotations

import json
import pathlib
import sys

import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from hkupstream import UPSTREAM                        # noqa: E402
from hkupstream.dataset import build, quality_report   # noqa: E402
from hkupstream.windows import START_CODONS            # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
RAW, INTERIM = ROOT / "data" / "raw", ROOT / "data" / "interim"
PROCESSED, RESULTS = ROOT / "data" / "processed", ROOT / "results"


def read(name):
    return json.loads((INTERIM / name).read_text(encoding="utf-8"))


def main() -> int:
    summaries = {int(k): v for k, v in read("summaries.json").items()}
    coords = {int(k): v for k, v in read("coordinates.json").items()}
    regions = {int(k): v for k, v in read("regions.json").items()}
    lineages = {int(k): v for k, v in read("lineages.json").items()}
    membership = {int(k): v for k, v in read("membership.json").items()}
    try:
        genome_gc = read("genome_gc.json")
    except FileNotFoundError:
        genome_gc = {}
        print("note: genome_gc.json missing, genome GC left empty")

    records = {gid: dict(seq=r["sequence"], acc=coords[gid]["accession"],
                         strand=coords[gid]["strand"],
                         chrstart=coords[gid]["start_codon_coord"],
                         region=tuple(r["bounds"]))
               for gid, r in regions.items()}
    summ = {gid: dict(name=s["name"],
                      organism=dict(taxid=s["taxid"], scientificname=s["species"]))
            for gid, s in summaries.items()}

    df = build(records, summ, lineages, membership, genome_gc, upstream=UPSTREAM)

    # --- the check against v1
    v1 = pd.concat([pd.read_excel(RAW / "v1_sequences.xlsx"),
                    pd.read_excel(RAW / "v1_ecoli_sequences.xlsx")])
    v1 = v1.drop_duplicates("ID").set_index("ID")["Pre-Sequence"]
    refetched = (df.set_index("gene_id")["window"] + df.set_index("gene_id")["start_codon"])
    shared = refetched.index.intersection(v1.index)
    agree = (refetched.loc[shared] == v1.loc[shared])
    print(f"windows refetched and compared with v1: {len(shared)}")
    print(f"  identical to the v1 string: {int(agree.sum())}")
    disagreeing = shared[~agree]
    if len(disagreeing):
        print(f"  disagreeing: {list(disagreeing)[:10]}")
        comparison = pd.DataFrame(dict(v1=v1.loc[disagreeing],
                                       refetched=refetched.loc[disagreeing]))
        RESULTS.mkdir(parents=True, exist_ok=True)
        comparison.to_csv(RESULTS / "v1_window_disagreements.csv")

    codon_counts = df["start_codon"].value_counts()
    print("\nstart codon at the 3' end of the v1 window:")
    print(f"  recognised start codons: {int(df['codon_is_start'].sum())}/{len(df)}")
    print("  " + ", ".join(f"{c}={n}" for c, n in codon_counts.head(6).items()))
    print(f"  (the analysed window excludes these {len(df)} codons entirely)")

    PROCESSED.mkdir(parents=True, exist_ok=True)
    df.to_csv(PROCESSED / "windows.csv", index=False)
    report = quality_report(df)
    RESULTS.mkdir(parents=True, exist_ok=True)
    report.to_csv(RESULTS / "dataset_quality.csv", index=False)
    print("\n" + report.T.to_string(header=False))
    print(f"\nwrote {PROCESSED / 'windows.csv'} ({len(df)} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
