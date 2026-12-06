import numpy as np

from hkupstream.sd import ANTI_SD, best_duplex, duplex_energy
from hkupstream.windows import (analysis_window, information_content, positions,
                                reverse_complement, start_codon)

FETCHED = "A" * 147 + "ATG"        # 150 nt fetched: 147 upstream + the codon


def test_the_codon_is_excluded_from_the_analysed_window():
    w = analysis_window(FETCHED, upstream=30, codon=3)
    assert len(w) == 30
    assert start_codon(FETCHED) == "ATG"
    assert "ATG" not in w


def test_positions_are_labelled_from_the_codon():
    assert positions(30)[0] == -30 and positions(30)[-1] == -1


def test_reverse_complement():
    assert reverse_complement("ATGC") == "GCAT"


def test_anti_sd_is_indexed_antiparallel():
    # the full six-base-pair SD helix must be reachable
    dg, offset, paired = best_duplex("TTTTTTTTAGGAGGTTTTTTTTTTTTTTTT")
    assert "AGGAGG" in paired
    assert dg < -8.0
    assert ANTI_SD.startswith("AUU")


def test_a_canonical_sd_beats_an_at_rich_window():
    strong, _, _ = best_duplex("TTTTTTTAGGAGGTTTTTTTTTTTTTTTTT")
    weak, _, _ = best_duplex("TATTTATTTATTTATTTATTTATTTATTTA")
    assert strong < weak


def test_duplex_energy_is_more_negative_for_a_longer_helix():
    short = duplex_energy("GGAG", "CCUC")
    long = duplex_energy("GGAGG", "CCUCC")
    assert long < short


def test_information_content_is_zero_for_a_flat_column():
    ic, freq = information_content(["ACGT", "CGTA", "GTAC", "TACG"])
    np.testing.assert_allclose(ic, 0.0, atol=1e-12)
    np.testing.assert_allclose(freq, 0.25)


def test_information_content_is_two_bits_for_an_invariant_column():
    ic, _ = information_content(["AA", "AC", "AG", "AT"])
    np.testing.assert_allclose(ic[0], 2.0)
