#!/usr/bin/env python3
"""Fetch coordinates, upstream regions, taxonomy and genome GC from NCBI.

Writes JSON caches under ``data/interim/`` and never refetches what is already
there, so the pipeline can be resumed and so a rerun does not hammer NCBI.
Delete a cache file to force that step again.

    python3 scripts/fetch_ncbi.py
"""
from __future__ import annotations

import argparse
import json
import pathlib
import sys
import time

import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from hkupstream import FETCH_UPSTREAM          # noqa: E402
from hkupstream import ncbi                    # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
INTERIM = ROOT / "data" / "interim"


def load(path: pathlib.Path, default):
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    return default


def save(path: pathlib.Path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=0, sort_keys=True), encoding="utf-8")


def gene_ids() -> dict[int, str]:
    """Every gene ID in the two v1 spreadsheets, with the set it belongs to."""
    main = pd.read_excel(RAW / "v1_sequences.xlsx")
    ecoli = pd.read_excel(RAW / "v1_ecoli_sequences.xlsx")
    membership: dict[int, str] = {}
    for gid in main["ID"]:
        membership[int(gid)] = "survey"
    for gid in ecoli["ID"]:
        membership[int(gid)] = "ecoli" if int(gid) not in membership else "both"
    return membership


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--upstream", type=int, default=FETCH_UPSTREAM)
    ap.add_argument("--gc-sample", type=int, default=50_000)
    args = ap.parse_args()

    membership = gene_ids()
    ids = sorted(membership)
    print(f"{len(ids)} unique gene IDs")
    save(INTERIM / "membership.json", {str(k): v for k, v in membership.items()})

    summaries = load(INTERIM / "summaries.json", {})
    todo = [i for i in ids if str(i) not in summaries]
    if todo:
        print(f"fetching {len(todo)} gene summaries")
        for gid, rec in ncbi.gene_summaries(todo).items():
            summaries[str(gid)] = dict(name=rec["name"], description=rec["description"],
                                       taxid=rec["organism"]["taxid"],
                                       species=rec["organism"]["scientificname"],
                                       genomicinfo=rec.get("genomicinfo"))
        save(INTERIM / "summaries.json", summaries)

    coords = load(INTERIM / "coordinates.json", {})
    todo = [i for i in ids if str(i) not in coords]
    if todo:
        print(f"resolving {len(todo)} placements")
        for n, gid in enumerate(todo, 1):
            c = ncbi.coordinates_from_summary(summaries[str(gid)])
            if c is None:
                c = ncbi.coordinates_from_xml(gid)
                time.sleep(ncbi.PAUSE)
            if c:
                coords[str(gid)] = c
            if n % 50 == 0:
                print(f"  {n}/{len(todo)}")
                save(INTERIM / "coordinates.json", coords)
        save(INTERIM / "coordinates.json", coords)
    missing = [i for i in ids if str(i) not in coords]
    print(f"placements: {len(coords)}; without one: {missing}")

    regions = load(INTERIM / "regions.json", {})
    todo = [i for i in ids if str(i) not in regions and str(i) in coords]
    if todo:
        print(f"fetching {len(todo)} upstream regions of {args.upstream} nt")
        for n, gid in enumerate(todo, 1):
            c = coords[str(gid)]
            seq, bounds = ncbi.fetch_region(c["accession"], c["start_codon_coord"],
                                            c["strand"], args.upstream)
            if seq and len(seq) == args.upstream + 3 and not set(seq) - set("ACGTN"):
                regions[str(gid)] = dict(sequence=seq, bounds=bounds)
            else:
                print(f"  skipped {gid}: {'off the replicon' if seq is None else len(seq)} nt")
            time.sleep(ncbi.PAUSE)
            if n % 75 == 0:
                print(f"  {n}/{len(todo)}")
                save(INTERIM / "regions.json", regions)
        save(INTERIM / "regions.json", regions)
    print(f"regions: {len(regions)}")

    lineages = load(INTERIM / "lineages.json", {})
    taxids = sorted({summaries[str(i)]["taxid"] for i in ids})
    todo = [t for t in taxids if str(t) not in lineages]
    if todo:
        print(f"fetching {len(todo)} lineages")
        for tid, rec in ncbi.lineages(todo).items():
            lineages[str(tid)] = rec
        save(INTERIM / "lineages.json", lineages)
    print(f"lineages: {len(lineages)}")

    gc = load(INTERIM / "genome_gc.json", {})
    accessions = sorted({regions and coords[g]["accession"] for g in coords})
    todo = [a for a in accessions if a.split(".")[0] not in gc]
    if todo:
        print(f"estimating genome GC from a {args.gc_sample // 1000} kb slice "
              f"of {len(todo)} replicons")
        lengths = ncbi.replicon_lengths(todo)
        for n, acc in enumerate(todo, 1):
            gc.update(ncbi.genome_gc([acc], lengths, args.gc_sample))
            if n % 50 == 0:
                print(f"  {n}/{len(todo)}")
                save(INTERIM / "genome_gc.json", gc)
        save(INTERIM / "genome_gc.json", gc)
    print(f"genome GC known for {len(gc)} replicons")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
