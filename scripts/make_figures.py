#!/usr/bin/env python3
"""Draw every figure from the result tables.

Each figure is one PNG in ``docs/media/``.  Nothing is computed here: if a
number appears in a figure it was written to ``results/`` by one of the
analysis scripts, so a figure can always be traced back to the run that made
its data.

    python3 scripts/make_figures.py
"""
from __future__ import annotations

import pathlib
import sys

import pandas as pd
from matplotlib import pyplot as plt

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from hkupstream import UPSTREAM                 # noqa: E402
from hkupstream import figures                  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
RESULTS, MEDIA = ROOT / "results", ROOT / "docs" / "media"


def build() -> dict[str, "plt.Figure"]:
    """Return every figure keyed by its file name, so a checker can reuse them."""
    figures.apply_style()
    windows = pd.read_csv(ROOT / "data" / "processed" / "windows.csv")
    survey = windows[windows["set"].isin(["survey", "both"])]
    out = {}

    out["frequency-vs-breadth.png"] = figures.frequency_versus_breadth(
        pd.read_csv(RESULTS / "kmer_breadth.csv"))

    out["pseudoreplication.png"] = figures.pseudoreplication(
        pd.read_csv(RESULTS / "v1_audit_kmer.csv"),
        pd.read_csv(RESULTS / "max_statistic.csv"))

    out["position-information.png"] = figures.position_information(
        survey.drop_duplicates("window")["window"].tolist(), UPSTREAM)

    out["sd-profile.png"] = figures.sd_profile(
        pd.read_csv(RESULTS / "sd_position_profile.csv"))

    out["gc-confounder.png"] = figures.gc_confounder(
        pd.read_csv(RESULTS / "sd_scores.csv").drop_duplicates("window"),
        pd.read_csv(RESULTS / "gc_motif_model.csv"),
        pd.read_csv(RESULTS / "gc_quartile_sd.csv"))

    frame_by_phylum = RESULTS / "frame_by_phylum.csv"
    if frame_by_phylum.exists():
        out["phylum-prediction.png"] = figures.phylum_prediction(
            pd.read_csv(frame_by_phylum),
            pd.read_csv(RESULTS / "frame_variance_components.csv"),
            pd.read_csv(RESULTS / "frame_gc_stratified.csv"))

    antisd = RESULTS / "frame_antisd_by_phylum.csv"
    if antisd.exists():
        out["three-checks.png"] = figures.three_checks(
            pd.read_csv(antisd),
            pd.read_csv(RESULTS / "frame_ribosomal_paired.csv"),
            pd.read_csv(RESULTS / "frame_by_start_codon.csv", index_col=0))

    out["holdout.png"] = figures.holdout(
        pd.read_csv(RESULTS / "holdout_roc.csv"),
        pd.read_csv(RESULTS / "holdout_sd.csv"),
        pd.read_csv(RESULTS / "holdout_kmers.csv"))
    return out


def main() -> int:
    MEDIA.mkdir(parents=True, exist_ok=True)
    for name, fig in build().items():
        path = MEDIA / name
        fig.savefig(path)
        plt.close(fig)
        print(f"wrote {path.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
