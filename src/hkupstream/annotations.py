"""Reading products and rRNA genes out of an NCBI feature table.

Two things are needed from the full annotation of each replicon, and both are
checks on the analysis rather than additions to it.

The **16S rRNA gene**, because every window so far was scored against the 3'
tail of *Escherichia coli*'s 16S.  If that tail differs between phyla, then
"Bacteroidota pairs weakly" could be an artefact of scoring Bacteroidota with
another clade's ribosome.  The literature says the anti-Shine--Dalgarno element
is present in Bacteroidetes 16S genes, but the analysis assumed it rather than
checking, so here each genome's own tail is extracted and used.

**Ribosomal protein genes**, because they are the canonical highly expressed
genes of a bacterium, and Ma et al. (2002) found Shine--Dalgarno strength to
track predicted expression.  Comparing them with the rest of the same genome is
a paired test: phylum, GC and annotation quality are all held fixed.
"""
from __future__ import annotations

import re

# "30S ribosomal subunit protein S20", "50S ribosomal protein L2" and the like,
# but not "ribosomal protein S12 methylthiotransferase RimO", which is an
# enzyme that modifies one.
RIBOSOMAL_PROTEIN = re.compile(
    r"^(?:(?:30S|50S|small|large)\s+)?ribosomal\s+(?:subunit\s+)?protein\s+[SLsl]\d+[A-Za-z]?$")
# the new uS12/bL9 nomenclature, used by some annotations
RIBOSOMAL_PROTEIN_NEW = re.compile(
    r"^(?:small|large)\s+ribosomal\s+subunit\s+protein\s+[ubeUBE][SLsl]\d+[A-Za-z]?$")


def is_ribosomal_protein(product: str) -> bool:
    product = (product or "").strip()
    return bool(RIBOSOMAL_PROTEIN.match(product)
                or RIBOSOMAL_PROTEIN_NEW.match(product))


def _product_after(lines: list[str], start: int) -> str:
    for line in lines[start + 1:start + 10]:
        if line.startswith("\t\t\tproduct\t"):
            return line.split("\t")[-1]
        if not line.startswith("\t\t\t"):
            break
    return ""


def parse_features(feature_table: str):
    """Return ``(cds, rrna)``: lists of ``(start, stop, strand, product)``.

    Coordinates are 1-based on the replicon; a feature truncated at an edge of
    the fetched region is dropped, as in :mod:`hkupstream.sampling`.
    """
    lines = feature_table.split("\n")
    cds, rrna = [], []
    for i, line in enumerate(lines):
        if line.endswith("\tCDS"):
            bucket = cds
        elif line.endswith("\trRNA"):
            bucket = rrna
        else:
            continue
        left, right, _ = line.split("\t")
        if left.startswith("<") or right.startswith(">"):
            continue
        a, b = int(left), int(right)
        lo, hi, strand = (a, b, "plus") if a < b else (b, a, "minus")
        bucket.append((lo, hi, strand, _product_after(lines, i)))
    return cds, rrna


def find_16s(rrna) -> tuple[int, int, str] | None:
    """The first annotated 16S rRNA gene, as ``(start, stop, strand)``."""
    for lo, hi, strand, product in rrna:
        if "16s" in (product or "").lower():
            return lo, hi, strand
    return None


def anti_sd_from_16s(sequence: str, length: int = 13) -> str:
    """The 3' tail of a 16S rRNA, indexed 3'->5' as :mod:`hkupstream.duplex` wants.

    The anti-Shine--Dalgarno element sits at the very 3' end of the 16S rRNA, so
    the tail is the last ``length`` bases of the gene, read back to front
    because pairing is antiparallel.
    """
    tail = sequence[-length:].upper().replace("T", "U")
    return tail[::-1]
