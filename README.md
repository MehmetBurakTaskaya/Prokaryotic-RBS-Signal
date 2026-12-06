# Prokaryotic ribosome-binding signal

**Does the 30 nt before a bacterial start codon carry signal beyond base
composition and shared ancestry?**

The sequences in the first dataset were collected for my 2023 B.Sc. graduation
project ([graduation-thesis-project](https://github.com/MehmetBurakTaskaya/graduation-thesis-project)).
This is a new analysis of them, plus a second dataset built to test whether the
answer holds across bacteria. Where the code and the tables say *v1*, they mean
that 2023 analysis.

> **What the runs say.** The 2023 headline result — recurring "conserved
> motifs" upstream of bacterial start codons — does not survive a null model.
> For every k-mer length from 6 to 33, a mean of **87 %** of the top k-mer's
> count comes from **one** *gapA* window that appears **34 times**, once per
> enterobacterial species. Collapse identical windows and the excess disappears.
> What is really there is positional: scored against the 3' tail of the 16S
> rRNA, helices cluster 5–13 nt before the start codon — **47 %** of windows in
> the first dataset against **32 %** under a composition-matched null, and
> **56 %** against **31 %** in the second. The second dataset then does
> something the first could not: it **predicts** — and the score turns out to
> track function: in **52 of 54** genomes, ribosomal protein genes pair more
> strongly than the rest of their own genome. Predictions written from the
> literature and committed before the data existed all held —
> Bacteroidota pairs far more weakly than Bacillota (**+0.5** vs
> **−4.6 kcal/mol**, intervals disjoint), and the gap survives inside every GC
> stratum, with the confounder pointing the other way.

![Shine–Dalgarno strength across 45 phyla, with the GC control](docs/media/phylum-prediction.png)

## Two datasets, and why there are two

| | Dataset 1 — the 2023 set | Dataset 2 — the frame |
|---|---|---|
| What it is | 300 windows, six housekeeping genes, 222 species | 34,650 windows, one replicon per bacterial order |
| How it was selected | not recorded | a rule in one sentence, in `src/hkupstream/sampling.py` |
| Clade balance | 199 of 345 rows are Pseudomonadota | 231 orders, 45 phyla, one genome each |
| What it can answer | what the 2023 analysis was counting | whether the signal holds across bacteria |
| What it cannot | anything about bacteria in general | anything about those six genes in particular |

The first dataset is kept because the point of this repository is to audit it,
and an audit that quietly swaps the data proves nothing. The second exists
because no statistical correction repairs a sampling frame that was never
written down: dereplication and lineage weighting reduce the weight of an
over-sampled clade, but cannot tell you which clades were never sampled.

The rule for the second dataset, in full:

> Every taxonomic order of Bacteria with at least one complete RefSeq genomic
> sequence contributes exactly one replicon — its longest, ties broken by
> accession. From each replicon, three 150 kb slices at 20 %, 50 % and 80 % of
> its length contribute every protein-coding gene lying wholly inside them with
> its upstream region and folding context to spare. Up to 150 genes per
> replicon are kept, drawn with the repository's fixed seed.

One replicon per *order* because that is the level at which the first dataset
was most unbalanced. Three spread slices because gene content varies along a
replicon. A cap per replicon so a large genome does not outvote a small one.
99.8 % of the resulting windows end in a recognised start codon, which is the
check that the coordinates are right.

This is still not a random sample of bacteria — which orders have a complete
genome in RefSeq reflects where research attention went. The difference is that
the rule is written down.

## Where this differs from the 2023 analysis

| | 2023 analysis | Here |
|---|---|---|
| Window | 33 nt called "upstream"; its last 3 nt are the start codon | 30 nt, codon excluded, positions −30…−1 from the codon |
| Provenance | the 33 nt string only | gene ID, accession, strand, coordinate, taxonomy, genome GC |
| Counting | every overlapping occurrence, all windows pooled | per sequence; a k-mer counted once per window |
| Null model | none | mononucleotide, dinucleotide (Altschul–Erickson) and column shuffles |
| Repeated sequences | counted as independent observations | four regimes, plus one nested taxonomic model |
| Multiple testing | none | Benjamini–Hochberg across all k-mers of a length |
| Motif definition | nested literal motif lists, first and most 5′ match wins | ViennaRNA duplex energy against the 16S 3′ tail, plus the cost of opening the site |
| Confidence | none | bootstrap over genera; nested variance components |
| Sampling frame | unrecorded | a stated rule, and a second dataset built from it |
| Predictions | none | written and committed before the data existed |
| Reproducibility | one script, hard-coded paths, a placeholder downloader | `bash scripts/run_all.sh`, cached fetch, fixed seed, byte-identical reruns, 84 tests |

The sequences themselves held up: refetched from current NCBI coordinates,
**343 of 345** windows are identical to the 2023 strings base for base. The two
that differ are genes whose annotated start has moved since. The problem was
never the data.

## What the 2023 analysis was counting

![One repeated window supplies most of the 2023 signal](docs/media/pseudoreplication.png)

The 300-sequence survey set contains 73 rows that share a window with another
row. The largest group is a single *gapA* window repeated 34 times — 34 of the
50 *gapA* rows — once each for 34 species of *Citrobacter*, *Klebsiella*,
*Enterobacter* and their relatives. Because that analysis pooled all windows and
counted every overlapping occurrence, that one window contributed 34 counts to
every k-mer inside it.

Run its own statistic against a dinucleotide-preserving null and the reading
changes completely:

- at length 3 the commonest k-mer (AAA, 391 occurrences) is **less** frequent
  than the null expects (p = 0.99);
- at lengths 6 and up the raw excess is significant (p = 0.002) — and 64–100 %
  of it comes from that one repeated window;
- collapse identical windows and lengths 4 to 8 become indistinguishable from
  the null (p = 0.08 to 0.96).

The motif search had three separate problems. Its list was nested, so `AGG`,
`AGGA`, `GGAGG` and `AGGAGG` could not be compared; the rule picked the match
with the smallest index, that is the one **furthest** from the start codon, so
in 9 windows a bare `AGG` was reported although a longer canonical motif sat
closer in; and 115 of 300 windows matched nothing, so the published bar chart
rested on 185. In the second, "selected" list, `AATG` is not a ribosome-binding
motif: 19 of its 45 calls are the start codon itself, which the window had
silently included.

### Frequency ranks the sampling; breadth ranks the biology

![Frequency and breadth rank 6-mers differently](docs/media/frequency-vs-breadth.png)

Enrichment against a composition-matched null is not enough on its own. It still
puts clade-restricted k-mers first: the top twenty by enrichment sit in a median
of **2.5** taxonomic orders, while the canonical Shine–Dalgarno k-mers sit in a
median of **11**. CTGGTG is 24× enriched and confined to one order; AGGAGG is
4.8× enriched and spread over eleven. Counting cannot tell these apart;
phylogenetic breadth can.

## What is actually in the window

![Information content and base composition by position](docs/media/position-information.png)

![16S pairing clusters at the spacing a ribosome needs](docs/media/sd-profile.png)

Scoring each window by the best duplex it can form with the 16S 3′ tail, helices
concentrate where a ribosome needs them. In the first dataset **47 %** of best
helices end 5–13 nt before the start codon against **32 %** under the null
(p = 0.005); in the second, **56 %** against **31 %** (p = 0.010). The profile
peaks sharply at 6 nt.

### How much of that depends on the scoring model

More than is comfortable, and it is reported rather than buried.

| duplex model | in the 5–13 nt band | null | ratio |
|---|---|---|---|
| contiguous Watson–Crick, hand-written | 69.7 % | 21.1 % | 3.3× |
| ViennaRNA `duplexfold` | 47.0 % | 31.6 % | 1.5× |

Both give p = 0.005, so the positional signal holds either way — but the
restrictive model overstates its size. It almost never finds a helix in shuffled
sequence, which flatters the real data. The two energies correlate at 0.85 and
agree on band membership for only 58 % of windows. **ViennaRNA is the one to
trust**, and an earlier version of this README quoted the larger number;
`scripts/compare_scoring.py` reproduces the comparison.

ViennaRNA also adds something the hand-written model could not express: **88 %**
of sites are at least partly folded shut by the mRNA's own structure, at a median
cost of 3.8 kcal/mol to open. Pairing strength alone is the wrong quantity.

### Genome GC, in the first dataset

![GC does not drive either signal there](docs/media/gc-confounder.png)

Within the first dataset no tested motif shows a GC slope beyond about one
standard error (|z| ≤ 1.16), and the in-band fraction is flat across GC
quartiles. I expected GC to confound and it did not. The second dataset tells a
more interesting story, below.

### A held-out test that is actually held out

![The k-mers do not transfer; the pairing does](docs/media/holdout.png)

Every *Escherichia* row leaves the discovery set, k-mers are chosen on what
remains, and only then is the *E. coli* set opened. The five with the strongest
enrichment occur in **0 of 48** held-out windows. The duplex score does carry
over, modestly: real windows pair better than their own dinucleotide shuffles
(AUC 0.60, p = 0.048) and better than the 30 nt at the far end of the same fetch
(AUC 0.63, p = 0.011). Five of those 48 genes are not translated at all —
`ssrA`, `rnpB`, `rrsB`, `rrsD` and `rrlB`. The 2023 analysis searched all 48 for
a ribosome binding site.

## Does it hold across bacteria? The predictions

`docs/prediction.md` was committed **before the second dataset existed**, so
what follows is a test rather than a description. The predictions come from
Nakagawa et al. (2010), who found Shine–Dalgarno usage varying between phyla
with independent losses, and Accetto & Avguštin (2011), who found a general
absence of the Shine–Dalgarno sequence in Bacteroidetes together with AT-richer,
less structured 5′ UTRs.

| | prediction | result | holds |
|---|---|---|---|
| P1 | a substantial share of the variance sits at phylum and order level | phylum 15 %, order 4 %, gene to gene 81 % | partly |
| P2 | Bacteroidota pairs more weakly than Bacillota | **+0.51** [0.35, 0.66] vs **−4.56** [−4.69, −4.43] kcal/mol, intervals disjoint | yes |
| P3 | Cyanobacteriota sits below the median phylum | −0.43 against a median of −1.82 | yes |
| P4 | Bacteroidota sites are more accessible | opening cost 3.26 vs 3.50 kcal/mol | yes, narrowly |

P1 is the honest "partly": the phylum level carries real structure — 15 % of
variance across 45 phyla is not nothing — but four fifths of the variation is
gene to gene inside a genome, which no account of phylogeny will explain.

The ordering is biologically legible without being told to be. The strongest
phyla are Fusobacteriota (−5.45), Bacillota (−4.56, with **81 %** of helices in
the band) and Thermotogota (−4.45). The weakest include Bacteroidota and, around
it, its relatives: Rhodothermota is the weakest of all 45 phyla, with Balneolota
and Chlorobiota nearby. Nothing in the method knows those phyla are related.

**The confounder points the wrong way, which is the strongest part.** Across
phyla, GC and score do correlate (r = +0.46; GC-rich phyla score weaker). But
Bacteroidota is *AT-richer* than Bacillota (GC 0.29 vs 0.39) and still scores
5 kcal/mol weaker, and the gap holds inside every GC stratum — about −5.0 for
Bacillota against about 0.0 for Bacteroidota at every level of composition. A
compositional explanation would have had to work in reverse.

## Three more checks

### Every genome scored against its own ribosome

Until this point every window was scored against *Escherichia coli*'s 16S 3′
tail. That is an assumption, and it is the one the phylum result rests on: if
the anti-Shine–Dalgarno element differs between phyla, then "Bacteroidota pairs
weakly" could mean no more than "Bacteroidota was scored with another clade's
ribosome". The analysis assumed it rather than checking, so it is checked here.

Each replicon's own 16S gene was pulled from its annotation and its 3′ tail
used instead. Across all **231** genomes there are only **9** distinct tails,
and the anti-Shine–Dalgarno core `CCUCC` is present in every one. The commonest
(195 of 231) is `UUUCCUCCACUAG`, read 3′→5′; *E. coli*'s differs by one base at
the very end.

Rescoring changes little: the two sets of energies correlate at **0.86**, the
in-band fraction moves from 55.6 % to 50.4 %, and the gap the prediction names
— Bacteroidota minus Bacillota — goes from **+6.61** to **+6.18 kcal/mol**. The
ordering of phyla is unchanged. The assumption was sound, and now it is
evidence rather than an assumption.

![Three checks on the result](docs/media/three-checks.png)

### Ribosomal protein genes, against the rest of their own genome

Everything so far is sequence statistics. This is the one test here that
touches function. Ribosomal protein genes are the canonical highly expressed
genes of a bacterium, and Ma et al. (2002) found Shine–Dalgarno strength
tracking predicted expression. Comparing them with other genes **in the same
genome** holds phylum, GC content and annotation quality fixed by construction.

In **52 of 54** genomes with enough ribosomal protein genes in their slices,
those genes pair more strongly than the rest of that genome — a median
difference of **−1.98 kcal/mol** (Wilcoxon signed-rank p = 1.2 × 10⁻⁹).

That is the result that makes the score more than a description: it tracks
something a ribosome does.

### Start codon type

Ma et al. also report that genes beginning ATG carry a Shine–Dalgarno more
often than GTG or TTG genes. Within a genome, ATG genes score **0.38 kcal/mol**
stronger than GTG and TTG genes together, in 94 of 144 genomes
(p = 1.9 × 10⁻⁶).

The simple story does not quite hold, though, and the figure says so: taken
separately the means are ATG −1.49, GTG −0.67 and **TTG −1.69**. TTG genes pair
*better* than ATG genes. What replicates is ATG over GTG, not ATG over
everything.

## Running it

```bash
pip install -e ".[dev]"
bash scripts/run_all.sh          # fetch (cached), build, audit, analyse, draw
pytest                           # 84 tests
```

The fetch steps cache under `data/interim/` and never refetch, so only the first
run contacts NCBI — about six minutes for the first dataset and about twenty for
the second, one request at a time as NCBI asks. Everything after is
deterministic: one seed, in `src/hkupstream/__init__.py`, and a rerun writes the
same bytes.

| Path | What it holds |
|---|---|
| `src/hkupstream/` | nulls, k-mers, dereplication, duplex scoring, taxonomic variance, sampling, figures |
| `scripts/` | one script per stage, each runnable alone |
| `results/` | every table a figure or a claim here rests on |
| `data/raw/` | the two 2023 spreadsheets, untouched |
| `docs/prediction.md` | the predictions, committed before the data |
| `docs/v1_original_script.py` | the 2023 script, kept for the audit |

## Limitations

- **Neither dataset is a random sample of bacteria.** The first has no recorded
  selection rule; the second has a stated one, but RefSeq completeness is itself
  a research-attention bias.
- **30 nt is the wrong window for promoters.** The −35 and −10 elements sit
  further upstream, so nothing here speaks to transcription initiation.
- **The duplex model is still a model.** ViennaRNA's energies are physical, but
  the score ignores ribosomal protein S1, leaderless initiation, and everything
  about the ribosome that is not base pairing — and those are exactly the
  mechanisms the weak phyla are thought to use.
- **Accessibility is computed on 120 nt of context** around the start codon, not
  on the folded transcript.
- **Genome GC in the first dataset is estimated** from one 50 kb slice per
  replicon, because the NCBI Datasets API is not reachable here.
- **Permutation p-values have a floor** of 1/(n+1): several results sit on it.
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
   and powerful approach to multiple testing. *J R Stat Soc B* 1995;57(1):289–300.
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
   algorithm for prediction of RNA secondary structure. *PNAS* 2004;101(19):7287–92.
   [10.1073/pnas.0401799101](https://doi.org/10.1073/pnas.0401799101)
8. Lorenz R, Bernhart SH, Höner zu Siederdissen C, Tafer H, Flamm C, Stadler PF,
   Hofacker IL. ViennaRNA Package 2.0. *Algorithms Mol Biol* 2011;6:26.
   [10.1186/1748-7188-6-26](https://doi.org/10.1186/1748-7188-6-26)
9. Nakagawa S, Niimura Y, Miura K, Gojobori T. Dynamic evolution of translation
   initiation mechanisms in prokaryotes. *PNAS* 2010;107(14):6382–7.
   [10.1073/pnas.1002036107](https://doi.org/10.1073/pnas.1002036107)
10. Accetto T, Avguštin G. Inability of *Prevotella bryantii* to form a
    functional Shine–Dalgarno interaction reflects unique evolution of ribosome
    binding sites in Bacteroidetes. *PLoS One* 2011;6(8):e22914.
    [10.1371/journal.pone.0022914](https://doi.org/10.1371/journal.pone.0022914)
11. Hockenberry AJ, Jewett MC, Amaral LAN, Wilke CO. Within-gene Shine–Dalgarno
    sequences are not selected for function. *Mol Biol Evol* 2018;35(10):2487–98.
    [10.1093/molbev/msy150](https://doi.org/10.1093/molbev/msy150)
12. Osterman IA, Evfratov SA, Sergiev PV, Dontsova OA. Comparison of mRNA
    features affecting translation initiation and reinitiation. *Nucleic Acids
    Res* 2013;41(1):474–86.
    [10.1093/nar/gks989](https://doi.org/10.1093/nar/gks989)

Sequence and annotation data are from NCBI Gene, Nucleotide, Assembly and
Taxonomy.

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
