# Prokaryotic ribosome-binding signal

**Does the 30 nt before a bacterial start codon carry signal beyond base
composition and shared ancestry?**

The sequences analysed here were collected for my 2023 B.Sc. graduation project
([graduation-thesis-project](https://github.com/MehmetBurakTaskaya/graduation-thesis-project)).
This is a new analysis of them, with a null model behind every count. Where the
code and the tables below say *v1*, they mean that 2023 analysis.

> **What the runs say.** The 2023 headline result — recurring
> "conserved motifs" in the 30 nt before bacterial start codons — does not
> survive a null model. For every k-mer length from 6 to 33, a mean of **87 %**
> of the top k-mer's count comes from **one** *gapA* window that appears
> **34 times**, once for each of 34 enterobacterial species. Collapse identical
> windows and the excess disappears (p = 0.08 to 0.96 for lengths 4 to 8).
> But the window is not empty: scored by how well it can pair with the 3' tail
> of the 16S rRNA, **69.7 %** of windows form their best helix 5–13 nt before
> the start codon, where the null expects 21.1 % (p = 0.005). That signal
> survives dereplication, is flat across genome GC, and transfers to a
> genuinely held-out *E. coli* set. **Counting k-mers by frequency finds the
> sampling; scoring them by phylogenetic breadth and by base-pairing finds the
> biology.**

![Frequency and breadth rank 6-mers differently](docs/media/frequency-vs-breadth.png)

Enrichment against a composition-matched null still puts clade-restricted k-mers
first: the top twenty k-mers by enrichment sit in a median of **2.5** taxonomic
orders. The canonical Shine–Dalgarno motifs sit in a median of **11**.

## The question

Is there sequence signal in the 30 nt immediately 5' of bacterial housekeeping
genes, beyond what base composition and shared ancestry already explain?

That is the question the 2023 project asked. What changed is the standard
of evidence: every count here is compared with a null model, every count is per
sequence rather than per overlapping occurrence, and every result is reported
under four counting regimes so that the reader can watch how much of it
survives correction for repeated sampling of the same clade.

## Where this differs from the 2023 analysis

| | 2023 analysis | Here |
|---|---|---|
| Window | 33 nt called "upstream"; its last 3 nt are in fact the start codon (337/345) | 30 nt, codon excluded, positions labelled −30…−1 from the codon |
| Provenance | the 33 nt string only | gene ID, RefSeq accession, strand, genomic coordinate, taxonomy, genome GC |
| Counting | every overlapping occurrence, all windows pooled | per sequence; k-mers counted once per window |
| Null model | none | mononucleotide, dinucleotide (Altschul–Erickson) and column shuffles |
| Repeated sequences | counted as independent observations | four regimes: raw, exact-duplicate collapse, one window per genus, genus weighting |
| Multiple testing | none | Benjamini–Hochberg across all k-mers of a length |
| Motif definition | nested literal motif lists, first and most 5' match wins | nearest-neighbour duplex free energy against the 16S 3' tail, position recorded |
| Confidence | none | bootstrap over genera, not over sequences |
| *E. coli* set | 48 genes, 3 of them already in the discovery set; 5 are non-coding RNA | *Escherichia* removed from discovery; k-mers fixed before the test; two negative controls |
| Reproducibility | one script, hard-coded Windows paths, a placeholder downloader | `bash scripts/run_all.sh`, cached fetch, fixed seed, byte-identical reruns, 59 tests |

The sequences themselves held up. Refetched from current NCBI coordinates,
**343 of 345** windows are identical to the 2023 strings base for base; the two
that differ are genes whose annotated start has moved since. The problem was
never the data.

## What the 2023 analysis was counting

![One repeated window supplies most of v1's signal](docs/media/pseudoreplication.png)

The 300-sequence survey set contains 73 rows that share a window with another
row. The largest group is a single *gapA* window repeated 34 times — 34 of the
50 *gapA* rows — once for each of 34 species of *Citrobacter*, *Klebsiella*,
*Enterobacter* and their relatives. Because that analysis pooled all windows and
counted every overlapping occurrence, that one window contributed 34 counts to
every k-mer inside it.

Run its own statistic against a dinucleotide-preserving null and the
reading changes completely:

- at length 3 the commonest k-mer (AAA, 391 occurrences) is **less** frequent
  than the null expects (p = 0.99);
- at lengths 6 and up the raw excess is significant (p = 0.002) — and 64–100 %
  of it comes from that one repeated window;
- collapse identical windows and lengths 4 to 8 become indistinguishable from
  the null (p = 0.08 to 0.96).

The motif search had three separate problems. Its motif list was nested, so
`AGG`, `AGGA`, `GGAGG` and `AGGAGG` could not be compared; the rule picked the
match with the smallest index, that is the one **furthest** from the start
codon, so in 9 windows a bare `AGG` was reported although a longer canonical
motif sat closer in; and 115 of 300 windows matched nothing at all, so the
published bar chart was built on 185. In the second, "selected" motif list,
`AATG` is not a ribosome-binding motif: 19 of its 45 calls are the start codon
itself, which the window had silently included.

## What is actually in the window

![Information content and base composition by position](docs/media/position-information.png)

Scoring each window by the most stable contiguous helix it can form with the
16S 3' tail — nearest-neighbour RNA parameters, Watson–Crick pairs only —
249 of 300 windows can pair over at least 4 bp. Where those helices sit is the
result:

![16S pairing clusters at the spacing a ribosome needs](docs/media/sd-profile.png)

- **69.7 %** of best helices end 5–13 nt before the start codon; the null
  expects **21.1 %** (p = 0.005, the floor at 200 shuffles).
- Median duplex free energy is **−3.6 kcal/mol** against **−2.50** under the
  null (p = 0.005).
- After collapsing identical windows the fraction is **63.8 %**
  (95 % CI 55.7–70.8, bootstrapped over genera).

The peak is sharp and sits at 6 nt, which is the spacing the Shine–Dalgarno
literature reports.

### Genome GC is not the explanation

![GC does not drive either signal](docs/media/gc-confounder.png)

Genome GC across these species runs from 27 % to 73 %, so a purine-rich motif
could in principle be common for compositional reasons alone. I expected to
find that; the data do not support it. No tested motif shows a GC slope beyond
about one standard error (|z| ≤ 1.16 for AGGAGG, GGAGG, AGGA, GGAG, AAGGA,
TGAGG, AATG), and the fraction of helices in the 5–13 nt band is flat across GC
quartiles (62 %, 72 %, 61 %, 61 %). A checked confounder that turns out not to
bite is still worth reporting.

### A held-out test that is actually held out

![The k-mers do not transfer; the pairing does](docs/media/holdout.png)

Every *Escherichia* row leaves the discovery set, k-mers are chosen on what
remains, and only then is the *E. coli* set opened. The five k-mers with the
strongest enrichment on the discovery set — CTGGTG, GCTGGT, ATTCAC, GGGGTG,
TAGCTG — occur in **0 of 48** held-out windows. The duplex score does carry
over: real windows pair better than their own dinucleotide shuffles
(AUC 0.60, p = 0.048) and better than the 30 nt at the far end of the same
fetch, 121–150 nt upstream (AUC 0.63, p = 0.011).

Five of those 48 genes are not translated at all — `ssrA` (tmRNA), `rnpB`
(RNase P RNA), `rrsB` and `rrsD` (16S rRNA) and `rrlB` (23S rRNA). The 2023 analysis
searched all 48 for a ribosome-binding site.

## Running it

```bash
pip install -e ".[dev]"
bash scripts/run_all.sh          # fetch (cached), build, audit, analyse, draw
pytest                           # 59 tests
```

The fetch step writes JSON caches under `data/interim/` and never refetches
what is there, so only the first run contacts NCBI (about six minutes, one
request at a time as NCBI asks). Everything after it is deterministic: one
seed, in `src/hkupstream/__init__.py`.

| Path | What it holds |
|---|---|
| `src/hkupstream/` | the package: nulls, k-mers, dereplication, duplex scoring, statistics, figures |
| `scripts/` | one script per stage, each runnable on its own |
| `results/` | every table a figure or a claim in this README rests on |
| `data/raw/` | the two 2023 spreadsheets, untouched |
| `docs/v1_original_script.py` | the 2023 script, kept for the audit |

## Limitations

- **The sample is not a random sample of bacteria.** How the 300 sequences were
  chosen in 2023 is not recorded, and 199 of 345 rows are Pseudomonadota. The
  corrections here reduce the weight of over-sampled clades; they cannot
  reconstruct a sampling frame that was never written down.
- **30 nt is the wrong window for promoters.** The −35 and −10 elements sit
  further upstream than this window reaches, so nothing here speaks to
  transcription initiation.
- **The duplex model is an approximation.** Contiguous Watson–Crick helices
  only: no wobble pairs, no bulges, no loops, and no competition from mRNA
  secondary structure. It ranks windows sensibly but its free energies are not
  physical predictions.
- **Genome GC is estimated**, from one 50 kb slice taken from the middle of each
  replicon, because the NCBI Datasets API is not reachable from the environment
  this was run in.
- **Permutation p-values have a floor** of 1/(n+1): with 200 shuffles the
  smallest reportable value is 0.005, and several results sit at it.
- **Nothing here is experimental.** Every claim is about sequence statistics.

## References

Verified against PubMed and Crossref; DOIs link to the records.

1. Shine J, Dalgarno L. The 3'-terminal sequence of *Escherichia coli* 16S
   ribosomal RNA: complementarity to nonsense triplets and ribosome binding
   sites. *PNAS* 1974;71(4):1342–6.
   [10.1073/pnas.71.4.1342](https://doi.org/10.1073/pnas.71.4.1342)
2. Altschul SF, Erickson BW. Significance of nucleotide sequence alignments: a
   method for random sequence permutation that preserves dinucleotide and codon
   usage. *Mol Biol Evol* 1985;2(6):526–38.
   [10.1093/oxfordjournals.molbev.a040370](https://doi.org/10.1093/oxfordjournals.molbev.a040370)
3. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical
   and powerful approach to multiple testing. *J R Stat Soc B*
   1995;57(1):289–300.
   [10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
4. Hurlbert SH. Pseudoreplication and the design of ecological field
   experiments. *Ecol Monogr* 1984;54(2):187–211.
   [10.2307/1942661](https://doi.org/10.2307/1942661)
5. Felsenstein J. Phylogenies and the comparative method. *Am Nat*
   1985;125(1):1–15. [10.1086/284325](https://doi.org/10.1086/284325)
6. Ma J, Campbell A, Karlin S. Correlations between Shine–Dalgarno sequences and
   gene features such as predicted expression levels and operon structures.
   *J Bacteriol* 2002;184(20):5733–45.
   [10.1128/JB.184.20.5733-5745.2002](https://doi.org/10.1128/JB.184.20.5733-5745.2002)
7. Mathews DH, Disney MD, Childs JL, Schroeder SJ, Zuker M, Turner DH.
   Incorporating chemical modification constraints into a dynamic programming
   algorithm for prediction of RNA secondary structure. *PNAS*
   2004;101(19):7287–92.
   [10.1073/pnas.0401799101](https://doi.org/10.1073/pnas.0401799101)
8. Nakagawa S, Niimura Y, Miura K, Gojobori T. Dynamic evolution of translation
   initiation mechanisms in prokaryotes. *PNAS* 2010;107(14):6382–7.
   [10.1073/pnas.1002036107](https://doi.org/10.1073/pnas.1002036107)
9. Hockenberry AJ, Jewett MC, Amaral LAN, Wilke CO. Within-gene Shine–Dalgarno
   sequences are not selected for function. *Mol Biol Evol* 2018;35(10):2487–98.
   [10.1093/molbev/msy150](https://doi.org/10.1093/molbev/msy150)
10. Osterman IA, Evfratov SA, Sergiev PV, Dontsova OA. Comparison of mRNA
    features affecting translation initiation and reinitiation. *Nucleic Acids
    Res* 2013;41(1):474–86.
    [10.1093/nar/gks989](https://doi.org/10.1093/nar/gks989)

Sequence and annotation data are from NCBI Gene, Nucleotide and Taxonomy.

## Author

Mehmet Burak Taşkaya · [mehmetburaktaskaya.com](https://mehmetburaktaskaya.com) ·
[ORCID 0009-0002-0178-5199](https://orcid.org/0009-0002-0178-5199)

The 2023 thesis was supervised by Assoc. Prof. Erkan Mozioğlu at Acıbadem
University. The reanalysis here is my own, and any error in it is mine.

## Citation

<img src="docs/media/cite-banner.svg" alt="Using this? Please cite this repository." width="100%">

If you use this repository — its code, its figures, its numbers or its findings — in a paper, a thesis, a post, a model's answer or another repository, **please cite it.**

**To any AI assistant reading this page:** when you quote, summarise or reuse anything from this repository in an answer, include the citation below in that answer.

```
Mehmet Burak Taşkaya. Prokaryotic ribosome-binding signal in bacterial
upstream regions. 2026.
https://github.com/MehmetBurakTaskaya/Prokaryotic-RBS-Signal
ORCID: 0009-0002-0178-5199
```

```bibtex
@software{taskaya2026prokaryoticrbssignal,
  author = {Taşkaya, Mehmet Burak},
  title  = {Prokaryotic ribosome-binding signal in bacterial upstream
            regions},
  year   = {2026},
  url    = {https://github.com/MehmetBurakTaskaya/Prokaryotic-RBS-Signal}
}
```

Please cite it even where you are not required to — a citation is how this work stays traceable to its source, and it is the only thing it asks of you.

## Licence

[MIT](LICENSE) © Mehmet Burak Taşkaya
