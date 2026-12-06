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

echo "== 1/10 fetching from NCBI (cached in data/interim/)"
python3 scripts/fetch_ncbi.py

echo "== 2/10 building the dataset and checking it against v1"
python3 scripts/build_dataset.py

echo "== 3/10 auditing v1's own statistics"
python3 scripts/audit_v1.py

echo "== 4/10 k-mer enrichment under the four counting regimes"
python3 scripts/analyse_enrichment.py --n-null "${N_NULL:-500}"

echo "== 5/10 Shine-Dalgarno position and strength"
python3 scripts/analyse_sd.py --n-null "${N_NULL_SD:-200}"

echo "== 6/10 the GC confounder"
python3 scripts/analyse_gc.py --n-null "${N_NULL:-500}"

echo "== 7/10 the held-out Escherichia coli test"
python3 scripts/analyse_holdout.py

echo "== 8/10 comparing the two duplex models"
python3 scripts/compare_scoring.py --n-null "${N_NULL_SD:-200}"

echo "== 9/10 the second dataset: one replicon per bacterial order"
echo "   (first run fetches from NCBI and takes about twenty minutes)"
python3 scripts/build_frame.py
python3 scripts/analyse_frame.py --n-null "${N_NULL_FRAME:-60}"

echo "== 10/10 the figures"
python3 scripts/make_figures.py

echo
echo "tables in results/, figures in docs/media/"
