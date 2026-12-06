"""Fetching from NCBI, with the coordinate arithmetic written out.

v1 shipped 33 nt strings with no accession, no coordinate and no strand, so a
reader could not check where a window came from.  Everything here is recorded,
and the reconstruction is verified against the v1 strings in
``scripts/build_dataset.py``: the two agree base for base, which is what
establishes that v1's extraction was sound and that its only window problem was
the undocumented start codon at the 3' end.

Only plain GET requests are made, one at a time, with a pause between them, as
NCBI asks of clients without an API key.
"""
from __future__ import annotations

import json
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
PAUSE = 0.36            # NCBI allows 3 requests a second without a key
ACC_PREFIXES = ("NC_", "NZ_", "AC_", "AP_", "CP", "AE", "AL", "BX", "CR")


def request(endpoint: str, retmode: str = "json", retries: int = 4, **params):
    params["retmode"] = retmode
    url = EUTILS + endpoint + "?" + urllib.parse.urlencode(params)
    last: Exception | None = None
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=60) as response:
                raw = response.read()
            return json.loads(raw) if retmode == "json" else raw.decode()
        except Exception as exc:          # transient 429/5xx or a dropped socket
            last = exc
            time.sleep(1.5 * (attempt + 1))
    raise last


def gene_summaries(gene_ids: list[int], batch: int = 150) -> dict[int, dict]:
    out: dict[int, dict] = {}
    for i in range(0, len(gene_ids), batch):
        chunk = gene_ids[i:i + batch]
        js = request("esummary.fcgi", db="gene", id=",".join(map(str, chunk)))
        for uid in js["result"]["uids"]:
            out[int(uid)] = js["result"][uid]
        time.sleep(PAUSE)
    return out


def coordinates_from_summary(summary: dict) -> dict | None:
    """Placement as esummary reports it: 0-based, and reversed when on the minus strand."""
    info = summary.get("genomicinfo")
    if not info:
        return None
    g = info[0]
    plus = g["chrstart"] <= g["chrstop"]
    return dict(accession=g["chraccver"], start_codon_coord=g["chrstart"],
                far_end=g["chrstop"], strand="plus" if plus else "minus")


def coordinates_from_xml(gene_id: int) -> dict | None:
    """Placement for the genes whose esummary record carries none.

    About half of the gene IDs in this dataset are recent enough that esummary
    returns an empty ``genomicinfo``; the full gene record still has the
    interval, so it is parsed here.  The XML gives ``from`` < ``to`` always and
    names the strand separately, unlike esummary.
    """
    root = ET.fromstring(request("efetch.fcgi", retmode="xml", db="gene", id=gene_id))
    best = None
    for commentary in root.iter("Gene-commentary"):
        accession = commentary.findtext("Gene-commentary_accession")
        if not accession or not accession.startswith(ACC_PREFIXES):
            continue
        interval = commentary.find(".//Seq-interval")
        if interval is None:
            continue
        frm = int(interval.findtext("Seq-interval_from"))
        to = int(interval.findtext("Seq-interval_to"))
        strand_node = interval.find(".//Na-strand")
        strand = strand_node.get("value") if strand_node is not None else "plus"
        version = commentary.findtext("Gene-commentary_version")
        full = f"{accession}.{version}" if version else accession
        rank = 0 if accession.startswith(("NC_", "NZ_")) else 1
        if best is None or rank < best[0]:
            best = (rank, full, frm, to, strand)
    if best is None:
        return None
    _, accession, frm, to, strand = best
    return dict(accession=accession,
                start_codon_coord=frm if strand == "plus" else to,
                far_end=to if strand == "plus" else frm, strand=strand)


def region_bounds(start_codon_coord: int, strand: str, upstream: int, codon: int = 3):
    """1-based inclusive bounds of `upstream` nt before the codon, plus the codon.

    ``start_codon_coord`` is the 0-based coordinate of the codon's first base in
    the gene's own reading direction, as both coordinate sources above report
    it.  On the plus strand the window runs leftwards from the codon; on the
    minus strand the gene reads right to left, so the upstream region lies at
    *higher* plus-strand coordinates and the fetch asks for the reverse
    complement.
    """
    if strand == "plus":
        return start_codon_coord + 1 - upstream, start_codon_coord + codon, 1
    return start_codon_coord + 1 - (codon - 1), start_codon_coord + 1 + upstream, 2


def fetch_region(accession: str, start_codon_coord: int, strand: str,
                 upstream: int, codon: int = 3):
    start, stop, ncbi_strand = region_bounds(start_codon_coord, strand, upstream, codon)
    if start < 1:                      # the window would run off the replicon
        return None, (start, stop, ncbi_strand)
    fasta = request("efetch.fcgi", retmode="text", db="nuccore", id=accession,
                    rettype="fasta", seq_start=start, seq_stop=stop, strand=ncbi_strand)
    return "".join(fasta.split("\n")[1:]).upper(), (start, stop, ncbi_strand)


def lineages(taxids: list[int], batch: int = 120) -> dict[int, dict]:
    out: dict[int, dict] = {}
    for i in range(0, len(taxids), batch):
        chunk = taxids[i:i + batch]
        root = ET.fromstring(request("efetch.fcgi", retmode="xml", db="taxonomy",
                                     id=",".join(map(str, chunk))))
        for taxon in root.findall("Taxon"):
            ranks = {t.findtext("Rank"): t.findtext("ScientificName")
                     for t in taxon.findall("./LineageEx/Taxon")}
            out[int(taxon.findtext("TaxId"))] = dict(
                name=taxon.findtext("ScientificName"), phylum=ranks.get("phylum"),
                tax_class=ranks.get("class"), order=ranks.get("order"),
                family=ranks.get("family"), genus=ranks.get("genus"))
        time.sleep(PAUSE)
    return out


def replicon_lengths(accessions: list[str], batch: int = 150) -> dict[str, int]:
    out: dict[str, int] = {}
    for i in range(0, len(accessions), batch):
        chunk = accessions[i:i + batch]
        js = request("esummary.fcgi", db="nuccore", id=",".join(chunk))
        for uid in js["result"]["uids"]:
            rec = js["result"][uid]
            out[rec["caption"]] = int(rec["slen"])
        time.sleep(PAUSE)
    return out


def genome_gc(accessions: list[str], lengths: dict[str, int], sample_nt: int = 50_000):
    """GC of a slice taken from the middle of each replicon.

    The NCBI Datasets API, which reports assembly-wide GC directly, is not
    reachable from this environment, so genome GC is estimated from one
    contiguous 50 kb sample per replicon, taken from the middle to avoid the
    origin-proximal bias.  The README states this as an approximation.
    """
    out: dict[str, float] = {}
    for accession in accessions:
        base = accession.split(".")[0]
        length = lengths.get(base)
        if not length:
            continue
        take = min(sample_nt, length)
        start = max(1, length // 2 - take // 2)
        fasta = request("efetch.fcgi", retmode="text", db="nuccore", id=accession,
                        rettype="fasta", seq_start=start, seq_stop=start + take - 1)
        seq = "".join(fasta.split("\n")[1:]).upper()
        acgt = sum(seq.count(b) for b in "ACGT")
        if acgt:
            out[base] = (seq.count("G") + seq.count("C")) / acgt
        time.sleep(PAUSE)
    return out
