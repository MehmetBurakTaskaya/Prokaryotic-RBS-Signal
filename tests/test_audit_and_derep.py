import pandas as pd

from hkupstream.audit import V1_CANONICAL, v1_rbs_call, v1_top_kmers, attribute_to_duplicates
from hkupstream.dereplicate import (breadth_table, clade_breadth,
                                    collapse_identical, family_breadth,
                                    genus_weights, regimes)


def test_v1_rule_prefers_the_motif_furthest_from_the_codon():
    # AGGAGG sits late, a bare AGG sits early: v1 reports the early AGG
    seq = "AGGTTTTTTTTTTTTTTTTTTAGGAGGTTTTTT"
    motif, index = v1_rbs_call(seq, V1_CANONICAL)
    assert motif == "AGG" and index == 0


def test_attribution_finds_a_planted_repeat():
    repeated = "ACGTACGTACGTACGTACGTACGTACGTACGT"
    seqs = [repeated] * 20 + ["TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT"] * 5
    table = attribute_to_duplicates(v1_top_kmers(seqs, max_k=8), seqs)
    row = table[table.k == 8].iloc[0]
    assert row["n_identical_copies_of_that_window"] == 20
    assert row["share_from_the_repeat"] == 1.0


def _frame():
    return pd.DataFrame(dict(
        gene_id=[1, 2, 3, 4],
        gene=["gapA"] * 4,
        species=["Citrobacter freundii", "Citrobacter werkmanii",
                 "Escherichia coli", "Bacillus subtilis"],
        window=["AAAA", "AAAA", "CCCC", "GGGG"]))


def test_identical_windows_collapse_and_record_their_members():
    out = collapse_identical(_frame())
    assert len(out) == 3
    assert int(out.loc[out.window == "AAAA", "n_rows"].iloc[0]) == 2
    assert int(out.loc[out.window == "AAAA", "n_species"].iloc[0]) == 2


def test_genus_weights_give_each_genus_one_unit():
    w = genus_weights(_frame())
    assert w.sum() == 3.0            # Citrobacter, Escherichia, Bacillus
    assert w[0] == w[1] == 0.5


def test_the_regimes_differ():
    r = regimes(_frame())
    assert len(r["raw"][0]) == 4
    assert len(r["dereplicated"][0]) == 3       # two Citrobacter rows share a window
    assert len(r["one_per_genus"][0]) == 3      # one gapA window per genus
    assert r["weighted"][1].sum() == 3.0


def test_family_breadth_counts_families_not_rows():
    df = _frame()
    df["family"] = ["Enterobacteriaceae"] * 3 + ["Bacillaceae"]
    assert family_breadth(df, "AAAA") == 1      # two rows, one family
    assert family_breadth(df, "C") == 1
    assert family_breadth(df, "G") == 1


def _taxonomy_frame():
    df = _frame()
    df["family"] = ["Enterobacteriaceae", "Enterobacteriaceae",
                    "Enterobacteriaceae", "Bacillaceae"]
    df["order"] = ["Enterobacterales"] * 3 + ["Caryophanales"]
    df["phylum"] = ["Pseudomonadota"] * 3 + ["Bacillota"]
    df["window"] = ["AAAACCCC", "AAAACCCC", "AAAAGGGG", "TTTTAAAA"]
    return df


def test_clade_breadth_is_not_inflated_by_repeated_rows():
    df = _taxonomy_frame()
    # AAAA is in all four rows but only two orders
    assert clade_breadth(df, "AAAA", "order") == 2
    assert clade_breadth(df, "AAAA", "phylum") == 2
    # AAAACCCC is in two rows, but both are Citrobacter: one genus, one order
    assert clade_breadth(df, "AAAACCCC", "order") == 1
    assert clade_breadth(df, "AAAACCCC", "genus") == 1
    assert family_breadth(df, "AAAACCCC") == 1


def test_breadth_table_has_one_row_per_word():
    out = breadth_table(_taxonomy_frame(), ["AAAA", "CCCC"])
    assert list(out["kmer"]) == ["AAAA", "CCCC"]
    assert set(["rows", "genera", "families", "orders", "phyla"]) <= set(out.columns)
    assert int(out.loc[out.kmer == "AAAA", "rows"].iloc[0]) == 4
