"""A sampling frame written down, instead of one nobody recorded.

The 2023 set is 300 sequences of six genes whose selection rule is lost, and
199 of its 345 rows are Pseudomonadota.  Nothing in that dataset can tell you
whether a pattern holds across bacteria or only across the clade that happened
to be sampled, and no statistical correction can repair a frame that was never
written down.

So this module builds a second dataset with a rule that fits in a sentence:

    every taxonomic order of Bacteria that has at least one complete RefSeq
    genomic sequence contributes exactly one replicon -- its longest, which is
    the main chromosome -- and from each replicon, three 150 kb slices at 20%,
    50% and 80% of its length contribute every protein-coding gene that lies
    wholly inside them with 30 nt of upstream sequence to spare.

One replicon per order, rather than per species or per genome, is the point:
it is the level at which the 2023 set was most badly unbalanced.  Three spread
slices rather than one, because gene content varies along a replicon and a
single window would sample that variation rather than the clade.

Nothing here is a random sample of bacteria either -- which orders have a
complete genome in RefSeq is itself a research-attention bias, and the README
says so.  The difference is that this rule is stated, so a reader can see what
it does and a later run can reproduce or change it.
"""
from __future__ import annotations

import re

from .ncbi import request

SLICE_FRACTIONS = (0.20, 0.50, 0.80)
SLICE_NT = 150_000
# Folding needs more sequence than the analysed window: whether the ribosome can
# reach the Shine--Dalgarno region depends on structure that forms outside it,
# on both sides of the start codon.  So a longer context is kept per gene, and
# the analysed window stays the 30 nt before the codon.
CONTEXT_UPSTREAM = 80
CONTEXT_DOWNSTREAM = 40
GENOME_QUERY = ('txid{taxid}[Organism:exp] AND srcdb_refseq[prop] '
                'AND "complete genome"[title] AND biomol_genomic[prop]')


def bacterial_orders() -> list[int]:
    """Every taxon of rank order under Bacteria, as NCBI Taxonomy lists it."""
    js = request("esearch.fcgi", db="taxonomy",
                 term="Bacteria[subtree] AND order[rank]", retmax=5000)
    return [int(i) for i in js["esearchresult"]["idlist"]]


def candidate_replicons(order_taxid: int, limit: int = 20) -> list[str]:
    js = request("esearch.fcgi", db="nuccore",
                 term=GENOME_QUERY.format(taxid=order_taxid), retmax=limit)
    return js["esearchresult"]["idlist"]


def replicon_records(uids: list[str], batch: int = 200) -> dict[str, dict]:
    """Accession, length and organism for each candidate, for choosing between them."""
    out: dict[str, dict] = {}
    for i in range(0, len(uids), batch):
        js = request("esummary.fcgi", db="nuccore", id=",".join(uids[i:i + batch]))
        for uid in js["result"]["uids"]:
            rec = js["result"][uid]
            out[uid] = dict(accession=rec.get("accessionversion") or rec.get("caption"),
                            length=int(rec.get("slen", 0)),
                            taxid=int(rec.get("taxid", 0)),
                            title=rec.get("title", ""))
    return out


def choose_replicon(records: dict[str, dict]) -> dict | None:
    """The longest sequence; ties broken by accession, so the choice is reproducible."""
    usable = [r for r in records.values()
              if r["length"] and "plasmid" not in r["title"].lower()]
    if not usable:
        return None
    return sorted(usable, key=lambda r: (-r["length"], r["accession"]))[0]


CDS_LINE = re.compile(r"^(<?\d+)\t(>?\d+)\tCDS$")


def parse_cds(feature_table: str) -> list[tuple[int, int, str]]:
    """CDS intervals from an NCBI feature table, as (start, stop, strand).

    Coordinates are 1-based within the fetched slice.  A feature running past
    an edge of the slice is marked with ``<`` or ``>`` and is dropped: its real
    start is outside, so its upstream region is not in hand.  On the minus
    strand the table gives the higher coordinate first, which is how the strand
    is read off.
    """
    out = []
    for line in feature_table.split("\n"):
        hit = CDS_LINE.match(line)
        if not hit:
            continue
        left, right = hit.group(1), hit.group(2)
        if left.startswith("<") or right.startswith(">"):
            continue
        a, b = int(left), int(right)
        out.append((a, b, "plus") if a < b else (b, a, "minus"))
    return out


def fetch_slice(accession: str, start: int, stop: int) -> tuple[str, str]:
    table = request("efetch.fcgi", retmode="text", db="nuccore", id=accession,
                    rettype="ft", seq_start=start, seq_stop=stop)
    fasta = request("efetch.fcgi", retmode="text", db="nuccore", id=accession,
                    rettype="fasta", seq_start=start, seq_stop=stop)
    return table, "".join(fasta.split("\n")[1:]).upper()


COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def _extract(sequence: str, anchor: int, strand: str, before: int, after: int):
    """`before` nt 5' of the start codon plus `after` nt from it, in gene orientation.

    ``anchor`` is the 1-based coordinate of the codon's first base on the plus
    strand for a plus-strand gene, and of its last base for a minus-strand one.
    """
    if strand == "plus":
        lo, hi = anchor - before, anchor + after - 1
        if lo < 1 or hi > len(sequence):
            return None
        out = sequence[lo - 1:hi]
    else:
        lo, hi = anchor - after + 1, anchor + before
        if lo < 1 or hi > len(sequence):
            return None
        out = sequence[lo - 1:hi].translate(COMPLEMENT)[::-1]
    if len(out) != before + after or set(out) - set("ACGT"):
        return None
    return out


def windows_from_slice(table: str, sequence: str, upstream: int,
                       codon: int = 3) -> list[dict]:
    """One record per CDS whose window and folding context are both in the slice.

    A gene whose context runs off the edge of the slice is dropped rather than
    padded, so every record carries the same amount of sequence and the folding
    energies stay comparable.
    """
    rows = []
    for start, stop, strand in parse_cds(table):
        anchor = start if strand == "plus" else stop
        fetched = _extract(sequence, anchor, strand, upstream, codon)
        if fetched is None:
            continue
        context = _extract(sequence, anchor, strand,
                           CONTEXT_UPSTREAM, codon + CONTEXT_DOWNSTREAM)
        if context is None:
            continue
        rows.append(dict(strand=strand, slice_start=start, slice_stop=stop,
                         fetched=fetched, context=context))
    return rows
