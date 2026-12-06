# Predictions, written before the second dataset was analysed

This file was committed before any result from `data/processed/frame_windows.csv`
existed. Its point is to make the next section of the README a test rather than
a description: a method that recovers a pattern it was never shown is worth more
than one that fits the data it was built on.

The first dataset could not carry a test like this. It has six genes from a
clade-skewed sample, and its Shine–Dalgarno result — helices concentrated 5–13 nt
before the start codon — is the thing the method was built to find. The second
dataset has one replicon per bacterial order, so it spans phyla that the
literature says differ in how they start translation.

## What the literature says

Nakagawa and colleagues (2010) measured Shine–Dalgarno usage across 277
prokaryotic genomes and reported that it varies between phyla while staying
similar within one, and that the Shine–Dalgarno sequence has been lost
independently in several lineages, which then rely on ribosomal protein S1 or on
leaderless mRNA instead. They name Cyanobacteria among the groups that appear to
have acquired a different mechanism.

Accetto and Avguštin (2011) analysed about forty Bacteroidetes genomes and found
a general absence of the Shine–Dalgarno sequence, together with a drop in GC
content and a reduced tendency to form secondary structure in the 5' UTR. Their
reporter experiments in *Prevotella bryantii* found no effect of adding or
removing a Shine–Dalgarno sequence, and they propose that S1 binding to an
unstructured 5' UTR selects the start codon instead.

## The predictions

**P1 — the signal is structured by phylum.** In a model with nested taxonomic
random effects, a substantial share of the variance in Shine–Dalgarno strength
sits at the phylum and order levels rather than within genera.

**P2 — Bacteroidota is weak, Bacillota is strong.** Windows from Bacteroidota
show markedly weaker 16S pairing, and a smaller fraction of helices in the
5–13 nt band, than windows from Bacillota.

**P3 — Cyanobacteriota is among the weaker phyla.** Its Shine–Dalgarno strength
sits below the median across phyla.

**P4 — Bacteroidota upstream regions are more accessible.** Their 5' UTRs are
AT-richer and less structured, so the energy needed to open the Shine–Dalgarno
region is *lower* in Bacteroidota than in Bacillota — the opposite direction from
the pairing strength. This one is worth stating separately because it tests the
accessibility calculation rather than the pairing calculation, and because a
method that simply reported "Bacteroidota is unusual everywhere" would fail it.

## What would count as a failure

If P2 and P3 do not hold, the duplex score is not measuring what it claims to
measure, and the first dataset's result should be read as a property of that
sample rather than as biology. That outcome goes in the README too.

## References

- Nakagawa S, Niimura Y, Miura K, Gojobori T. Dynamic evolution of translation
  initiation mechanisms in prokaryotes. *PNAS* 2010;107(14):6382–7.
  [10.1073/pnas.1002036107](https://doi.org/10.1073/pnas.1002036107)
- Accetto T, Avguštin G. Inability of *Prevotella bryantii* to form a functional
  Shine–Dalgarno interaction reflects unique evolution of ribosome binding sites
  in Bacteroidetes. *PLoS One* 2011;6(8):e22914.
  [10.1371/journal.pone.0022914](https://doi.org/10.1371/journal.pone.0022914)
- Seničar L, Accetto T. The 5' untranslated mRNA region base content can greatly
  affect translation initiation in the absence of secondary structures in
  *Prevotella bryantii* TC1-1. *FEMS Microbiol Lett* 2015;362(1):1–4.
  [10.1093/femsle/fnu023](https://doi.org/10.1093/femsle/fnu023)
