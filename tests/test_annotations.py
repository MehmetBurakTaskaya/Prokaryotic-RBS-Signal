"""The product patterns decide which genes count as ribosomal, so they are pinned.

RefSeq names ribosomal proteins "30S ribosomal subunit protein S20" in current
annotations and "50S ribosomal protein L2" in older ones, and it also names
enzymes that modify them. A pattern that matched only "ribosomal protein" would
have found six genes in Escherichia coli instead of fifty-six, and every one of
the six would have been a modification enzyme.
"""
import pytest

from hkupstream.annotations import (anti_sd_from_16s, find_16s,
                                    is_ribosomal_protein, parse_features)

RIBOSOMAL = [
    "30S ribosomal subunit protein S20",
    "50S ribosomal subunit protein L36B",
    "50S ribosomal protein L2",
    "small ribosomal subunit protein uS12",
    "large ribosomal subunit protein bL9",
]
NOT_RIBOSOMAL = [
    "ribosomal protein S12 methylthiotransferase RimO",
    "ribosomal protein S6 modification protein",
    "ribosomal silencing factor RsfS",
    "16S ribosomal RNA",
    "ribosome-binding ATPase YchF",
    "DNA gyrase subunit B",
    "",
]


@pytest.mark.parametrize("product", RIBOSOMAL)
def test_ribosomal_products_are_recognised(product):
    assert is_ribosomal_protein(product)


@pytest.mark.parametrize("product", NOT_RIBOSOMAL)
def test_modifying_enzymes_and_rrna_are_not(product):
    assert not is_ribosomal_protein(product)


TABLE = "\n".join([
    ">Feature ref|NC_TEST.1|",
    "<1\t500\tCDS",
    "\t\t\tproduct\t30S ribosomal subunit protein S20",
    "600\t1400\tCDS",
    "\t\t\tproduct\t50S ribosomal protein L2",
    "2600\t1800\tCDS",
    "\t\t\tproduct\tDNA gyrase subunit B",
    "3000\t4500\trRNA",
    "\t\t\tproduct\t16S ribosomal RNA",
])


def test_parse_features_drops_truncated_and_reads_the_strand():
    cds, rrna = parse_features(TABLE)
    assert len(cds) == 2, "the feature starting before the region must be dropped"
    assert (600, 1400, "plus") == cds[0][:3]
    assert (1800, 2600, "minus") == cds[1][:3]
    assert cds[0][3] == "50S ribosomal protein L2"
    assert find_16s(rrna) == (3000, 4500, "plus")


def test_find_16s_returns_none_without_one():
    assert find_16s([(1, 100, "plus", "23S ribosomal RNA")]) is None


def test_anti_sd_tail_is_rna_and_reversed():
    gene = "A" * 1000 + "GATCACCTCCTTA"
    tail = anti_sd_from_16s(gene, 13)
    assert tail == "AUUCCUCCACUAG", "the tail must read 3'->5' for antiparallel pairing"
    assert "T" not in tail
