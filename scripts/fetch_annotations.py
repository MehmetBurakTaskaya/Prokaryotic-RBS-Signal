#!/usr/bin/env python3
"""Fetch each replicon's full annotation: its 16S tail and its gene products.

Two checks need this and neither is optional.  Scoring every genome against
E. coli's 16S assumes the anti-Shine--Dalgarno element is the same everywhere;
that assumption is what makes "Bacteroidota pairs weakly" meaningful or
circular.  And ribosomal protein genes can only be told apart from the rest by
their annotated product.

    python3 scripts/fetch_annotations.py
"""
from __future__ import annotations

import json
import pathlib
import sys
import time

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from hkupstream import ncbi                                       # noqa: E402
from hkupstream.annotations import (anti_sd_from_16s, find_16s,   # noqa: E402
                                    is_ribosomal_protein, parse_features)

ROOT = pathlib.Path(__file__).resolve().parents[1]
INTERIM = ROOT / "data" / "interim"
TAIL = 13


def load(name, default):
    p = INTERIM / name
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else default


def save(name, obj):
    (INTERIM / name).write_text(json.dumps(obj, indent=0, sort_keys=True),
                                encoding="utf-8")


def main() -> int:
    chosen = load("frame_chosen.json", {})
    slices = load("frame_windows.json", {})
    out = load("frame_annotations.json", {})
    todo = [o for o in chosen if o not in out]
    print(f"{len(chosen)} replicons, {len(todo)} still to annotate")

    for n, order in enumerate(todo, 1):
        rec = chosen[order]
        try:
            table = ncbi.request("efetch.fcgi", retmode="text", db="nuccore",
                                 id=rec["accession"], rettype="ft")
        except Exception as exc:
            print(f"  {rec['accession']}: {type(exc).__name__}")
            out[order] = dict(anti_sd=None, ribosomal_starts=[], n_cds=0)
            continue
        cds, rrna = parse_features(table)

        anti_sd = None
        hit = find_16s(rrna)
        if hit:
            lo, hi, strand = hit
            try:
                fasta = ncbi.request("efetch.fcgi", retmode="text", db="nuccore",
                                     id=rec["accession"], rettype="fasta",
                                     seq_start=lo, seq_stop=hi,
                                     strand=1 if strand == "plus" else 2)
                gene = "".join(fasta.split("\n")[1:]).upper()
                if len(gene) > 1000 and not set(gene) - set("ACGTN"):
                    anti_sd = anti_sd_from_16s(gene, TAIL)
            except Exception as exc:
                print(f"  {rec['accession']} 16S: {type(exc).__name__}")
            time.sleep(ncbi.PAUSE)

        # A window is matched back to its gene by the gene's LOW coordinate on
        # the replicon, because that is what the slice records for both
        # strands; storing only the start codon's coordinate would match
        # plus-strand genes and silently miss every minus-strand one.
        ribosomal = sorted({lo for lo, hi, strand, product in cds
                            if is_ribosomal_protein(product)})
        out[order] = dict(anti_sd=anti_sd, ribosomal_lows=ribosomal,
                          n_cds=len(cds), n_ribosomal=len(ribosomal),
                          sixteen_s_found=bool(hit))
        time.sleep(ncbi.PAUSE)
        if n % 20 == 0:
            print(f"  {n}/{len(todo)}")
            save("frame_annotations.json", out)
    save("frame_annotations.json", out)

    with_tail = [v for v in out.values() if v.get("anti_sd")]
    print(f"\n16S tail recovered for {len(with_tail)}/{len(out)} replicons")
    tails = {}
    for v in with_tail:
        tails[v["anti_sd"]] = tails.get(v["anti_sd"], 0) + 1
    print("the five commonest tails (indexed 3'->5'):")
    for tail, count in sorted(tails.items(), key=lambda kv: -kv[1])[:5]:
        print(f"  {tail}  x{count}")
    print(f"distinct tails: {len(tails)}")
    ribo = sum(v.get("n_ribosomal", 0) for v in out.values())
    print(f"ribosomal protein genes annotated across all replicons: {ribo}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
