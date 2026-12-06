import numpy as np

from hkupstream.stats import benjamini_hochberg, cluster_bootstrap, empirical_p


def test_bh_matches_a_worked_example():
    p = np.array([0.001, 0.008, 0.039, 0.041, 0.042, 0.06, 0.074, 0.205])
    q = benjamini_hochberg(p)
    assert np.all(np.diff(q[np.argsort(p)]) >= -1e-12), "q must be monotone in p"
    assert q.max() <= 1.0
    np.testing.assert_allclose(q[0], 0.008, atol=1e-9)


def test_bh_leaves_a_single_test_alone():
    np.testing.assert_allclose(benjamini_hochberg(np.array([0.03])), [0.03])


def test_empirical_p_is_never_zero():
    assert empirical_p(99.0, np.zeros(100)) == 1 / 101


def test_cluster_bootstrap_interval_widens_with_clustered_data():
    rng = np.random.default_rng(0)
    values = np.concatenate([rng.normal(0, 1, 50), rng.normal(3, 1, 50)])
    one_per_cluster = np.arange(100)
    two_clusters = np.repeat([0, 1], 50)
    _, lo_a, hi_a = cluster_bootstrap(values, one_per_cluster, seed=1)
    _, lo_b, hi_b = cluster_bootstrap(values, two_clusters, seed=1)
    assert (hi_b - lo_b) > (hi_a - lo_a)


def test_enrichment_output_order_is_reproducible():
    """Ties in q must not reorder the table between runs.

    Every number can be identical and the file still change, which makes a
    diff useless for telling a real change from a reshuffle.
    """
    from hkupstream.kmers import enrichment_from_null, null_pass

    windows = ["AGGAGGTTACGCATTCACTAACAAATAGCTG",
               "TTATTCACTAACAAATAGCTGGTGGAATATA",
               "GCGTAATAAACTGTAGCAGGAAGGAACAGCA",
               "GGTCGACTTGTCAGCGAGCTGAGGAACCCTA"] * 5
    runs = []
    for _ in range(3):
        presence, _ = null_pass(windows, [4], "dinucleotide", 25, seed=3)
        runs.append(enrichment_from_null(windows, 4, presence[4], min_sequences=2))
    for other in runs[1:]:
        assert list(runs[0]["kmer"]) == list(other["kmer"])
        assert runs[0].equals(other)
