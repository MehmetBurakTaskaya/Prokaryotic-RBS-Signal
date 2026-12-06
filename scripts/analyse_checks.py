#!/usr/bin/env python3
"""Three checks on the second dataset's result, two of them overdue.

1. **Every genome scored against its own ribosome.** Until now each window was
   scored against *E. coli*'s 16S 3' tail. If that tail differs between phyla,
   "Bacteroidota pairs weakly" could mean no more than "Bacteroidota was scored
   with the wrong ribosome". Each replicon's own tail is extracted and the
   windows are scored again.
2. **Ribosomal protein genes against the rest of their own genome.** They are
   the canonical highly expressed genes, and Ma et al. (2002) found
   Shine--Dalgarno strength tracking predicted expression. Comparing them
   within a genome holds phylum, GC and annotation quality fixed.
3. **Start codon type.** Ma et al. also report that ATG genes carry a
   Shine--Dalgarno more often than GTG or TTG genes.

    python3 scripts/analyse_checks.py
"""
from __future__ import annotations

import argparse
import json
import pathlib
import sys

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from hkupstream import UPSTREAM                           # noqa: E402
from hkupstream.duplex import SD_BAND, best_duplex        # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
RESULTS, INTERIM = ROOT / "results", ROOT / "data" / "interim"
MIN_PER_GROUP = 8      # ribosomal protein genes falling inside the slices


def main() -> int:
    argparse.ArgumentParser().parse_args()
    scored = pd.read_csv(RESULTS / "frame_scores.csv")
    ann = json.loads((INTERIM / "frame_annotations.json").read_text(encoding="utf-8"))
    scored["order_taxid"] = scored["order_taxid"].astype(str)

    # ---------------------------------------------------------------- 1. anti-SD
    tails = {o: v["anti_sd"] for o, v in ann.items() if v.get("anti_sd")}
    print(f"16S tail recovered for {len(tails)} of {len(ann)} replicons; "
          f"{len(set(tails.values()))} distinct tails")
    common = pd.Series(list(tails.values())).value_counts()
    print("the five commonest (3'->5'):")
    print(common.head(5).to_string())

    own = scored[scored["order_taxid"].isin(tails)].copy()
    rescored = [best_duplex(w, tails[o])
                for w, o in zip(own["window"], own["order_taxid"])]
    own["dg_own"] = [r[0] for r in rescored]
    own["offset_own"] = [r[1] for r in rescored]
    own["in_band_own"] = [r[1] is not None and SD_BAND[0] <= r[1] <= SD_BAND[1]
                          for r in rescored]
    own.to_csv(RESULTS / "frame_own_antisd.csv", index=False)
    print(f"\nscored against its own 16S tail: {len(own)} windows")
    print(f"  correlation with the E. coli-scored energies: "
          f"{np.corrcoef(own['dg_duplex'], own['dg_own'])[0, 1]:.3f}")
    print(f"  in-band fraction: {own['in_sd_band'].mean():.3f} (E. coli tail) "
          f"vs {own['in_band_own'].mean():.3f} (own tail)")

    by_phylum = (own.groupby("phylum")
                 .agg(n=("dg_own", "size"), ecoli_tail=("dg_duplex", "mean"),
                      own_tail=("dg_own", "mean"))
                 .query("n >= 150").sort_values("own_tail"))
    by_phylum.to_csv(RESULTS / "frame_antisd_by_phylum.csv")
    print("\n  mean duplex energy per phylum, both ways (strongest first):")
    print(by_phylum.round(3).head(6).to_string())
    print("  ...")
    print(by_phylum.round(3).tail(6).to_string())
    for a, b in (("Bacteroidota", "Bacillota"),):
        if a in by_phylum.index and b in by_phylum.index:
            gap_e = by_phylum.loc[a, "ecoli_tail"] - by_phylum.loc[b, "ecoli_tail"]
            gap_o = by_phylum.loc[a, "own_tail"] - by_phylum.loc[b, "own_tail"]
            print(f"\n  P2 gap ({a} minus {b}): {gap_e:+.2f} with the E. coli tail, "
                  f"{gap_o:+.2f} with each genome's own tail")

    # ------------------------------------------------- 2. ribosomal proteins
    # A genome has about fifty ribosomal protein genes among several thousand,
    # so the 150-gene sample that the main analysis uses carries only two or
    # three of them: far too few for a within-genome test.  The cache still
    # holds every window the slices produced, so the ribosomal ones are taken
    # from there and scored, and the already-scored sample stands as the
    # comparison group from the same genome.
    from hkupstream.duplex import score_row
    from hkupstream.sampling import CONTEXT_UPSTREAM
    cache = json.loads((INTERIM / "frame_windows.json").read_text(encoding="utf-8"))
    rows = []
    for order, group in scored.groupby("order_taxid"):
        lows = set(ann.get(order, {}).get("ribosomal_lows", []))
        if not lows or order not in cache:
            continue
        ribo_windows = [w for w in cache[order]
                        if (w["slice_offset"] + w["slice_start"] - 1) in lows]
        sampled_low = group["slice_offset"] + group["cds_start"] - 1
        other = group.loc[~sampled_low.isin(lows), "dg_total"]
        if len(ribo_windows) < MIN_PER_GROUP or len(other) < 50:
            continue
        scores = [score_row(w["fetched"][:-3], w.get("context"),
                            UPSTREAM, CONTEXT_UPSTREAM)["dg_total"]
                  for w in ribo_windows]
        rows.append(dict(order_taxid=order, phylum=group["phylum"].iloc[0],
                         n_ribosomal=len(scores), n_other=int(len(other)),
                         ribosomal=float(np.median(scores)),
                         other=float(other.median())))
    paired = pd.DataFrame(rows)
    if len(paired):
        paired["difference"] = paired["ribosomal"] - paired["other"]
        paired.to_csv(RESULTS / "frame_ribosomal_paired.csv", index=False)
        test = stats.wilcoxon(paired["difference"])
        print(f"\nribosomal protein genes against the rest of the same genome, "
              f"{len(paired)} genomes with at least {MIN_PER_GROUP} ribosomal "
              f"protein genes in their slices:")
        print(f"  median difference {paired['difference'].median():+.3f} kcal/mol "
              f"(negative = ribosomal genes pair better)")
        print(f"  genomes where they pair better: "
              f"{int((paired['difference'] < 0).sum())}/{len(paired)}")
        print(f"  Wilcoxon signed-rank p = {test.pvalue:.3g}")
    else:
        print("\nnot enough ribosomal protein windows to make the paired test")

    # ------------------------------------------------------- 3. start codon
    codons = scored[scored["start_codon"].isin(["ATG", "GTG", "TTG"])]
    by_codon = (codons.groupby("start_codon")
                .agg(n=("dg_total", "size"), median=("dg_total", "median"),
                     mean=("dg_total", "mean"), in_band=("in_sd_band", "mean")))
    by_codon.to_csv(RESULTS / "frame_by_start_codon.csv")
    print("\nby start codon:")
    print(by_codon.round(3).to_string())
    diffs = []
    for _, group in codons.groupby("order_taxid"):
        atg = group.loc[group["start_codon"] == "ATG", "dg_total"]
        rest = group.loc[group["start_codon"] != "ATG", "dg_total"]
        if len(atg) >= 20 and len(rest) >= 20:
            diffs.append(atg.median() - rest.median())
    if diffs:
        diffs = np.array(diffs)
        test = stats.wilcoxon(diffs)
        pd.DataFrame(dict(difference=diffs)).to_csv(
            RESULTS / "frame_start_codon_paired.csv", index=False)
        print(f"  within genome, ATG minus GTG/TTG: median {np.median(diffs):+.3f} "
              f"kcal/mol across {len(diffs)} genomes, "
              f"{int((diffs < 0).sum())} of them negative, p = {test.pvalue:.3g}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
