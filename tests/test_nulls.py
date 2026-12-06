"""The null models are the load-bearing part of every claim, so they are tested."""
from collections import Counter

import numpy as np
import pytest

from hkupstream.nulls import (column_shuffle, dinucleotide_shuffle,
                              mononucleotide_shuffle, shuffled_sets)

SEQ = "AGGAGGTTACGCATTCACTAACAAATAGCTG"


def dinucs(seq):
    return Counter(a + b for a, b in zip(seq, seq[1:]))


@pytest.mark.parametrize("seed", range(25))
def test_dinucleotide_shuffle_preserves_doublets(seed):
    rng = np.random.default_rng(seed)
    out = dinucleotide_shuffle(SEQ, rng)
    assert len(out) == len(SEQ)
    assert dinucs(out) == dinucs(SEQ)
    assert out[0] == SEQ[0] and out[-1] == SEQ[-1]


@pytest.mark.parametrize("seed", range(10))
def test_mononucleotide_shuffle_preserves_composition(seed):
    rng = np.random.default_rng(seed)
    out = mononucleotide_shuffle(SEQ, rng)
    assert Counter(out) == Counter(SEQ)


def test_dinucleotide_shuffle_actually_moves_something():
    rng = np.random.default_rng(0)
    outs = {dinucleotide_shuffle(SEQ, rng) for _ in range(40)}
    assert len(outs) > 1, "a shuffle that never changes the sequence is not a null"


def test_column_shuffle_preserves_each_column():
    windows = ["AAAA", "CCCC", "GGGG", "TTTT"]
    out = column_shuffle(windows, np.random.default_rng(1))
    for j in range(4):
        assert Counter(w[j] for w in out) == Counter(w[j] for w in windows)


def test_shuffled_sets_is_reproducible():
    a = list(shuffled_sets([SEQ], "dinucleotide", 3, seed=7))
    b = list(shuffled_sets([SEQ], "dinucleotide", 3, seed=7))
    assert a == b
