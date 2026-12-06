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

echo "== 1/7 fetching from NCBI (cached in data/interim/)"
python3 scripts/fetch_ncbi.py

echo "== 2/7 building the dataset and checking it against v1"
python3 scripts/build_dataset.py

echo "== 3/7 auditing v1's own statistics"
python3 scripts/audit_v1.py

echo "== 4/7 k-mer enrichment under the four counting regimes"
python3 scripts/analyse_enrichment.py --n-null "${N_NULL:-500}"

echo "== 5/7 Shine-Dalgarno position and strength"
python3 scripts/analyse_sd.py --n-null "${N_NULL_SD:-200}"

echo "== 6/7 the GC confounder"
python3 scripts/analyse_gc.py --n-null "${N_NULL:-500}"

echo "== 7/7 the held-out Escherichia coli test, then the figures"
python3 scripts/analyse_holdout.py
python3 scripts/make_figures.py

echo
echo "tables in results/, figures in docs/media/"
