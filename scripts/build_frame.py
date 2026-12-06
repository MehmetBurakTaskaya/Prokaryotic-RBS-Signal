#!/usr/bin/env python3
"""Build the second dataset: one replicon per bacterial order.

The rule is in :mod:`hkupstream.sampling`.  Everything this script fetches is
cached under ``data/interim/frame_*.json``, so a second run goes nowhere near
NCBI, and an interrupted run resumes where it stopped.

    python3 scripts/build_frame.py [--per-genome 150]
"""
from __future__ import annotations

import argparse
import json
import pathlib
import random
import sys
import time

import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from hkupstream import SEED, UPSTREAM                      # noqa: E402
from hkupstream import ncbi, sampling                      # noqa: E402
from hkupstream.windows import START_CODONS, gc_fraction   # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
INTERIM, PROCESSED = ROOT / "data" / "interim", ROOT / "data" / "processed"
RESULTS = ROOT / "results"


def load(name, default):
    p = INTERIM / name
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else default


def save(name, obj):
    INTERIM.mkdir(parents=True, exist_ok=True)
    (INTERIM / name).write_text(json.dumps(obj, indent=0, sort_keys=True),
                                encoding="utf-8")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-genome", type=int, default=150,
                    help="windows kept per replicon, sampled with the fixed seed")
    ap.add_argument("--upstream", type=int, default=UPSTREAM)
    args = ap.parse_args()

    orders = load("frame_orders.json", None)
    if orders is None:
        orders = sampling.bacterial_orders()
        save("frame_orders.json", orders)
    print(f"bacterial orders in NCBI Taxonomy: {len(orders)}")

    candidates = load("frame_candidates.json", {})
    todo = [o for o in orders if str(o) not in candidates]
    if todo:
        print(f"looking for a complete RefSeq genome in {len(todo)} orders")
        for n, order in enumerate(todo, 1):
            try:
                candidates[str(order)] = sampling.candidate_replicons(order)
            except Exception as exc:
                print(f"  order {order}: {type(exc).__name__}")
                candidates[str(order)] = []
            time.sleep(ncbi.PAUSE)
            if n % 100 == 0:
                print(f"  {n}/{len(todo)}")
                save("frame_candidates.json", candidates)
        save("frame_candidates.json", candidates)
    with_genome = {o: v for o, v in candidates.items() if v}
    print(f"orders with at least one complete RefSeq genome: {len(with_genome)}")

    records = load("frame_replicon_records.json", {})
    wanted = sorted({u for v in with_genome.values() for u in v})
    missing = [u for u in wanted if u not in records]
    if missing:
        print(f"describing {len(missing)} candidate replicons")
        records.update(sampling.replicon_records(missing))
        save("frame_replicon_records.json", records)

    chosen = load("frame_chosen.json", {})
    if not chosen:
        for order, uids in with_genome.items():
            pick = sampling.choose_replicon({u: records[u] for u in uids if u in records})
            if pick:
                chosen[order] = pick
        save("frame_chosen.json", chosen)
    print(f"replicons chosen: {len(chosen)}")

    slices = load("frame_windows.json", {})
    todo = [o for o in chosen if o not in slices]
    if todo:
        print(f"fetching {len(todo)} replicons x {len(sampling.SLICE_FRACTIONS)} slices")
        for n, order in enumerate(todo, 1):
            rec = chosen[order]
            rows = []
            for fraction in sampling.SLICE_FRACTIONS:
                start = max(1, int(rec["length"] * fraction) - sampling.SLICE_NT // 2)
                stop = min(rec["length"], start + sampling.SLICE_NT - 1)
                if stop - start < 20_000:
                    continue
                try:
                    table, seq = sampling.fetch_slice(rec["accession"], start, stop)
                except Exception as exc:
                    print(f"  {rec['accession']}: {type(exc).__name__}")
                    continue
                for row in sampling.windows_from_slice(table, seq, args.upstream):
                    row["slice_offset"] = start
                    rows.append(row)
                time.sleep(ncbi.PAUSE)
            slices[order] = rows
            if n % 25 == 0:
                print(f"  {n}/{len(todo)} ({sum(len(v) for v in slices.values())} windows)")
                save("frame_windows.json", slices)
        save("frame_windows.json", slices)

    taxids = sorted({rec["taxid"] for rec in chosen.values()})
    lineages = load("frame_lineages.json", {})
    todo = [t for t in taxids if str(t) not in lineages]
    if todo:
        print(f"fetching {len(todo)} lineages")
        for tid, rec in ncbi.lineages(todo).items():
            lineages[str(tid)] = rec
        save("frame_lineages.json", lineages)

    rng = random.Random(SEED)
    rows = []
    for order, windows in slices.items():
        if not windows:
            continue
        rec = chosen[order]
        lin = lineages.get(str(rec["taxid"]), {})
        keep = windows if len(windows) <= args.per_genome else rng.sample(
            sorted(windows, key=lambda r: (r["slice_offset"], r["slice_start"])),
            args.per_genome)
        for row in keep:
            fetched = row["fetched"]
            rows.append(dict(
                order_taxid=int(order), accession=rec["accession"],
                replicon_length=rec["length"], taxid=rec["taxid"],
                species=lin.get("name"), genus=lin.get("genus"),
                family=lin.get("family"), order=lin.get("order"),
                tax_class=lin.get("tax_class"), phylum=lin.get("phylum"),
                strand=row["strand"], slice_offset=row["slice_offset"],
                cds_start=row["slice_start"], fetched=fetched,
                context=row["context"],
                window=fetched[:-3], start_codon=fetched[-3:],
                window_gc=gc_fraction(fetched[:-3])))
    df = pd.DataFrame(rows)
    df["codon_is_start"] = df["start_codon"].isin(START_CODONS)
    PROCESSED.mkdir(parents=True, exist_ok=True)
    df.to_csv(PROCESSED / "frame_windows.csv", index=False)

    RESULTS.mkdir(parents=True, exist_ok=True)
    summary = pd.DataFrame([dict(
        n_windows=len(df), n_replicons=df["accession"].nunique(),
        n_orders=df["order"].nunique(), n_phyla=df["phylum"].nunique(),
        n_genera=df["genus"].nunique(),
        windows_per_replicon=round(len(df) / max(df["accession"].nunique(), 1), 1),
        pct_codon_is_start=round(100 * df["codon_is_start"].mean(), 2),
        window_gc_mean=round(float(df["window_gc"].mean()), 3))])
    summary.to_csv(RESULTS / "frame_summary.csv", index=False)
    print("\n" + summary.T.to_string(header=False))
    print(f"\nwindows per phylum:\n{df['phylum'].value_counts().head(12).to_string()}")
    print(f"\nwrote {PROCESSED / 'frame_windows.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
