#!/usr/bin/env bash
# The whole analysis, in order, from the two v1 spreadsheets to the figures.
#
#   bash scripts/run_all.sh
#
# The fetch step caches under data/interim/ and skips whatever is already there,
# so a second run does not go back to NCBI.  Everything after it is
# deterministic: one seed, fixed in src/hkupstream/__init__.py.
set -euo pipefail
cd "$(dirname "$0")/.."

echo "== 1/11 fetching from NCBI (cached in data/interim/)"
python3 scripts/fetch_ncbi.py

echo "== 2/11 building the dataset and checking it against v1"
python3 scripts/build_dataset.py

echo "== 3/11 auditing v1's own statistics"
python3 scripts/audit_v1.py

echo "== 4/11 k-mer enrichment under the four counting regimes"
python3 scripts/analyse_enrichment.py --n-null "${N_NULL:-500}"

echo "== 5/11 Shine-Dalgarno position and strength"
python3 scripts/analyse_sd.py --n-null "${N_NULL_SD:-200}"

echo "== 6/11 the GC confounder"
python3 scripts/analyse_gc.py --n-null "${N_NULL:-500}"

echo "== 7/11 the held-out Escherichia coli test"
python3 scripts/analyse_holdout.py

echo "== 8/11 comparing the two duplex models"
python3 scripts/compare_scoring.py --n-null "${N_NULL_SD:-200}"

echo "== 9/11 the second dataset: one replicon per bacterial order"
echo "   (first run fetches from NCBI and takes about twenty minutes)"
python3 scripts/build_frame.py
python3 scripts/analyse_frame.py --n-null "${N_NULL_FRAME:-60}"

echo "== 10/11 each genome's own 16S tail, ribosomal proteins, start codons"
echo "   (the first run downloads a full annotation per replicon, about forty minutes)"
python3 scripts/fetch_annotations.py
python3 scripts/analyse_checks.py

echo "== 11/11 the figures"
python3 scripts/make_figures.py

echo
echo "tables in results/, figures in docs/media/"
