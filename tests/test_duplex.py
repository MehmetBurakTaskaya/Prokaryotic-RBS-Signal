"""The ViennaRNA score replaces a hand-written model, so its conventions are pinned."""
import pytest

from hkupstream import duplex

pytest.importorskip("RNA")

SD = "CCCCCCCCCCAGGAGGCCCCCCCCCCCCCC"      # AGGAGG at 1-based 11-16
AT_RICH = "TATTTATTTATTTATTTATTTATTTATTTA"


def test_a_canonical_motif_pairs_and_an_at_rich_window_does_not():
    dg, offset, last = duplex.best_duplex(SD)
    assert dg < -8.0
    assert last >= 16, "the reported index must be the last paired base of the window"
    assert offset == len(SD) - last
    assert duplex.best_duplex(AT_RICH) == (0.0, None, None)


def test_offset_moves_with_the_motif():
    near = "C" * 20 + "AGGAGG" + "CCCC"
    far = "AGGAGG" + "C" * 24
    assert duplex.best_duplex(near)[1] < duplex.best_duplex(far)[1]


def test_opening_energy_is_zero_for_an_unpaired_region():
    free = "A" * 30 + "AGGAGG" + "A" * 34
    assert duplex.opening_energy(free, 30, 36) == pytest.approx(0.0, abs=1e-9)


def test_opening_energy_is_positive_when_the_motif_is_in_a_stem():
    stem = "A" * 30 + "AGGAGG" + "A" * 8 + "CCTCCT" + "A" * 20
    assert duplex.opening_energy(stem, 30, 36) > 5.0


def test_opening_energy_is_never_negative():
    for seq in ("A" * 60, "GCGCGCGCGCGCGCGCGCGCGCGCGCGCGC", SD + "A" * 30):
        assert duplex.opening_energy(seq, 10, 18) >= -1e-9


def test_total_is_never_better_than_the_duplex_alone():
    context = "A" * 50 + SD + "ATG" + "A" * 40
    row = duplex.score_row(SD, context, upstream=30, context_upstream=80)
    assert row["dg_total"] >= row["dg_duplex"] - 1e-9
    assert row["dg_opening"] >= -1e-9
