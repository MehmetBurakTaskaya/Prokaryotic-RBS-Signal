"""The figures, each built by a function that returns its matplotlib figure.

Style is set here in plain matplotlib rather than through any external helper,
so that the figures look the same on anyone's machine after ``pip install -e .``

Conventions kept throughout: positions are distances from the start codon, the
Shine--Dalgarno band (5 to 13 nt) is the same shaded span in every panel that
has a position axis, the three counting regimes keep one colour each, and a
null model is drawn as a band rather than a line wherever one exists.
"""
from __future__ import annotations

import matplotlib as mpl
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt

PAGE, COLUMN = 7.2, 3.5          # inches: a journal page width and one column
SD_BAND = (5, 13)

FOCAL = "#8f2d6e"
REGIME_COLOUR = {"raw": "#b4444f", "dereplicated": "#2f6f8f", "weighted": "#6b7a3a"}
NULL_GREY = "#9aa0a6"
META_GREY = "#5f6368"
BASE_COLOUR = {"A": "#2f6f8f", "C": "#b4844f", "G": "#4a7a4a", "T": "#b4444f"}


def apply_style(base: int = 9) -> None:
    mpl.rcParams.update({
        "figure.dpi": 120, "savefig.dpi": 400, "savefig.bbox": "tight",
        "font.size": base, "axes.titlesize": base, "axes.labelsize": base,
        "legend.fontsize": base - 1, "xtick.labelsize": base - 2,
        "ytick.labelsize": base - 2,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlelocation": "left", "axes.titleweight": "regular",
        "xtick.direction": "out", "ytick.direction": "out",
        "legend.frameon": False, "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def _letter(ax, letter: str, dx: float = -0.16, dy: float = 1.04) -> None:
    ax.text(dx, dy, letter, transform=ax.transAxes, fontweight="bold",
            fontsize=mpl.rcParams["font.size"] + 1, va="bottom", ha="left")


def _sd_span(ax, signed: bool = False) -> None:
    """Shade the Shine--Dalgarno band.

    Two position conventions are in use and they have opposite signs.  A panel
    whose axis is a signed position relative to the start codon runs -30..-1,
    so the band is -13..-5; a panel whose axis is a distance from the codon
    runs 1..30, so the band is 5..13.  Shading the wrong one puts an empty
    stripe off the end of the data.
    """
    lo, hi = (-SD_BAND[1], -SD_BAND[0]) if signed else SD_BAND
    ax.axvspan(lo, hi, color=FOCAL, alpha=0.08, lw=0, zorder=0)


def pseudoreplication(kmer_audit: pd.DataFrame, max_statistic: pd.DataFrame):
    """What v1's "most frequent subsequence" was actually counting."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(PAGE, 2.9))

    obs = max_statistic[max_statistic.regime == "raw"].sort_values("k")
    der = max_statistic[max_statistic.regime == "dereplicated"].sort_values("k")
    ax1.fill_between(obs["k"], obs["null_max_p95"], color=NULL_GREY, alpha=0.35,
                     lw=0, label="null, 95th percentile")
    ax1.plot(obs["k"], obs["observed_max"], "o-", color=REGIME_COLOUR["raw"],
             ms=3.5, lw=1.6, label="as v1 counted it")
    ax1.plot(der["k"], der["observed_max"], "s-", color=REGIME_COLOUR["dereplicated"],
             ms=3.5, lw=1.6, label="identical windows collapsed")
    ax1.set_yscale("log")
    ax1.set_xlabel("k-mer length (nt)")
    ax1.set_ylabel("occurrences of the\ncommonest k-mer")
    ax1.set_title("The commonest k-mer is common\nbecause one window repeats")
    ax1.legend(loc="upper right")
    ax1.margins(0.04)
    _letter(ax1, "a")

    long_kmers = kmer_audit[kmer_audit.k >= 4]
    ax2.bar(long_kmers["k"], 100 * long_kmers["share_from_the_repeat"],
            color=FOCAL, width=0.72)
    ax2.set_xlabel("k-mer length (nt)")
    ax2.set_ylabel("share of occurrences from\nthat one repeated window (%)")
    ax2.set_ylim(0, 105)
    ax2.set_title("One gapA window, 34 identical copies")
    ax2.margins(x=0.02)
    _letter(ax2, "b")
    fig.tight_layout()
    return fig


def position_information(windows: list[str], upstream: int):
    """Per-position information content and base composition, anchored on the codon."""
    from .windows import information_content

    composition = {}
    joined = "".join(windows)
    for base in "ACGT":
        composition[base] = joined.count(base) / len(joined)
    ic, freq = information_content(windows, background=composition)
    positions = np.arange(-upstream, 0)

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(PAGE, 4.1), sharex=True,
                                   gridspec_kw={"height_ratios": [1, 1.15]})
    ax1.bar(positions, ic, color=FOCAL, width=0.8)
    ax1.set_ylabel("information\n(bits over background)")
    ax1.set_title("Only the bases nearest the start codon are constrained")
    _sd_span(ax1, signed=True)
    ax1.margins(y=0.08)
    _letter(ax1, "a")

    # The four lines converge near the start codon, so end labels would sit on
    # top of each other whatever spacing they were given.  A frameless legend
    # in the panel's own whitespace reads better here than direct labelling.
    for i, base in enumerate("ACGT"):
        ax2.plot(positions, 100 * freq[i], "-", lw=1.6, color=BASE_COLOUR[base],
                 label=base)
    ax2.legend(loc="upper left", ncol=4, columnspacing=1.1, handlelength=1.4)
    ax2.axhline(25, color=META_GREY, lw=0.8, ls=":")
    _sd_span(ax2, signed=True)
    ax2.set_xlabel("position relative to the start codon (nt)")
    ax2.set_ylabel("base at this position (%)")
    ax2.margins(x=0.03)
    _letter(ax2, "b")
    fig.tight_layout()
    return fig


def sd_profile(profile: pd.DataFrame):
    """Where the 16S helices end, against a dinucleotide-preserving null."""
    fig, ax = plt.subplots(figsize=(COLUMN * 1.5, 2.8))
    x = profile["nt_upstream_of_codon"]
    ax.fill_between(x, profile["null_p05"], profile["null_p95"], color=NULL_GREY,
                    alpha=0.35, lw=0, label="null, 5th–95th percentile")
    ax.plot(x, profile["null_mean"], "-", color=NULL_GREY, lw=1.2, label="null mean")
    ax.plot(x, profile["observed"], "o-", color=FOCAL, ms=3.2, lw=1.6,
            label="observed")
    _sd_span(ax)
    ax.set_xlabel("nt between the helix and the start codon")
    ax.set_ylabel("windows")
    ax.set_title("16S pairing clusters where a ribosome needs it")
    ax.legend(loc="upper right")
    ax.margins(0.04)
    fig.tight_layout()
    return fig


def gc_confounder(scored: pd.DataFrame, gc_model: pd.DataFrame,
                  quartiles: pd.DataFrame, motif: str = "GGAGG"):
    """Whether composition explains the motif, and whether it explains the spacing.

    The expectation going in was that a purine-rich motif would track genome GC.
    In this dataset it does not: the logistic slope is within about one standard
    error of zero for every k-mer tested.  The panel is kept because a checked
    confounder that turns out not to bite is a result, not a non-result.
    """
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(PAGE, 2.9))

    present = scored["window"].str.contains(motif, regex=False)
    gc = scored["genome_gc"]
    edges = np.linspace(gc.min(), gc.max(), 9)
    centres = 0.5 * (edges[:-1] + edges[1:])
    binned = pd.cut(gc, edges, include_lowest=True)
    frac = present.groupby(binned, observed=False).mean().to_numpy()
    n = present.groupby(binned, observed=False).size().to_numpy()
    ax1.plot(100 * centres, 100 * frac, "o", color=FOCAL, ms=4,
             label=f"windows containing {motif}")
    row = gc_model[gc_model.motif == motif].iloc[0]
    grid = np.linspace(gc.min(), gc.max(), 200)
    curve = 1 / (1 + np.exp(-(row["intercept"] + row["slope"] * grid)))
    ax1.plot(100 * grid, 100 * curve, "-", color=FOCAL, lw=1.6,
             label="logistic fit")
    ax1.set_xlabel("genome GC (%)")
    ax1.set_ylabel(f"windows containing {motif} (%)")
    direction = "falls with" if row["slope"] < 0 else "rises with"
    ax1.set_title(f"{motif} shows no clear GC trend (z = {row['z']:+.2f})"
                  if abs(row["z"]) < 2 else f"{motif} {direction} genome GC")
    ax1.legend(loc="lower left", bbox_to_anchor=(0.0, -0.02))
    ax1.margins(0.08)
    ax1.text(0.98, 0.95, f"{int(n.sum())} windows in 8 GC bins",
             transform=ax1.transAxes, ha="right", va="top", color=META_GREY,
             fontsize=mpl.rcParams["legend.fontsize"])
    _letter(ax1, "a")

    x = np.arange(len(quartiles))
    ax2.errorbar(x, 100 * quartiles["fraction_in_sd_band"],
                 yerr=[100 * (quartiles["fraction_in_sd_band"] - quartiles["ci_low"]),
                       100 * (quartiles["ci_high"] - quartiles["fraction_in_sd_band"])],
                 fmt="o", color=FOCAL, ms=5, capsize=3, lw=1.4)
    ax2.set_xticks(x)
    ax2.set_xticklabels([f"{100 * g:.0f}%" for g in quartiles["genome_gc_mean"]])
    ax2.set_xlabel("genome GC, quartile mean")
    ax2.set_ylabel("helices in the 5–13 nt band (%)")
    ax2.set_title("The spacing signal is flat across GC")
    ax2.set_ylim(0, 100)
    ax2.margins(x=0.12)
    ax2.text(0.02, 0.04, "bars: 95% CI, bootstrapped over genera",
             transform=ax2.transAxes, color=META_GREY,
             fontsize=mpl.rcParams["legend.fontsize"])
    _letter(ax2, "b")
    fig.tight_layout()
    return fig


def holdout(roc_table: pd.DataFrame, sd_table: pd.DataFrame,
            kmer_table: pd.DataFrame):
    """The held-out test: the k-mers transfer not at all, the pairing does."""
    fig, (ax0, ax) = plt.subplots(1, 2, figsize=(PAGE, 3.0))

    kmers = kmer_table[kmer_table["control"] == "shuffled"].reset_index(drop=True)
    y = np.arange(len(kmers))
    h = 0.36
    ax0.barh(y - h / 2, 100 * kmers["fraction_in_discovery"], height=h,
             color=NULL_GREY)
    ax0.barh(y + h / 2, 100 * kmers["fraction_in_ecoli"], height=h, color=FOCAL)
    for i, yi in enumerate(y):
        ax0.annotate("0 of 48" if i else "held-out E. coli: 0 of 48",
                     (0.08, yi + h / 2), va="center", color=META_GREY,
                     fontsize=mpl.rcParams["legend.fontsize"])
    first = 100 * kmers["fraction_in_discovery"].iloc[0]
    ax0.annotate("discovery set", (first, -h / 2), textcoords="offset points",
                 xytext=(4, 0), va="center", color=META_GREY,
                 fontsize=mpl.rcParams["legend.fontsize"])
    ax0.set_yticks(y)
    ax0.set_yticklabels(kmers["kmer"])
    ax0.set_xlabel("windows containing the k-mer (%)")
    ax0.set_title("K-mers picked on the discovery set\ncarry over to none of the 48 genes")
    ax0.invert_yaxis()
    ax0.margins(x=0.22)
    _letter(ax0, "a")

    _holdout_roc_panel(ax, roc_table, sd_table)
    _letter(ax, "b")
    fig.tight_layout()
    return fig


def _holdout_roc_panel(ax, roc_table: pd.DataFrame, sd_table: pd.DataFrame):
    ax.plot([0, 1], [0, 1], ":", color=META_GREY, lw=1.0, label="chance")
    ax.plot(roc_table["fpr"], roc_table["tpr"], "-", color=FOCAL, lw=1.8,
            label="real vs shuffled")
    auc = sd_table.loc[sd_table.control == "shuffled", "auc"].iloc[0]
    ax.annotate(f"AUC {auc:.2f}", (0.55, 0.35), color=FOCAL)
    ax.set_xlabel("false positive rate")
    ax.set_ylabel("true positive rate")
    ax.set_title("16S pairing does transfer")
    ax.set_aspect("equal")
    ax.legend(loc="lower right")
    ax.margins(0.02)
    return ax

def _stagger_labels(ax, rows, colour, side: int = 1):
    """Label points, alternating the vertical offset so neighbours do not collide."""
    offsets = (7, -11, 15, -19, 23)
    for i, (_, r) in enumerate(rows.iterrows()):
        ax.annotate(r["kmer"], (r["ratio"], r["orders"]),
                    textcoords="offset points",
                    xytext=(6 * side, offsets[i % len(offsets)]),
                    ha="left" if side > 0 else "right", color=colour,
                    fontsize=mpl.rcParams["legend.fontsize"])


def frequency_versus_breadth(breadth: pd.DataFrame):
    """The result in one panel: frequency and phylogenetic breadth disagree.

    Enrichment against a composition-matched null still ranks clade-restricted
    k-mers first, because a k-mer repeated across one over-sampled order looks
    enriched however the null is built.  The number of taxonomic orders
    carrying a k-mer cannot be inflated that way, and under it the canonical
    Shine--Dalgarno k-mers come out on top.
    """
    fig, ax = plt.subplots(figsize=(COLUMN * 1.6, 3.2))
    other = breadth[~breadth["is_canonical_sd"]]
    sd = breadth[breadth["is_canonical_sd"]]
    ax.scatter(other["ratio"], other["orders"], s=14, color=NULL_GREY, alpha=0.55,
               lw=0, label="all other 6-mers")
    ax.scatter(sd["ratio"], sd["orders"], s=42, color=FOCAL, lw=0,
               label="canonical Shine–Dalgarno motifs")
    # Labelling all five canonical motifs crowds one corner, because they sit
    # close together by construction.  The legend already names the class, so
    # only the best known of them is labelled, plus the three k-mers that top
    # the frequency ranking.
    named = sd[sd["kmer"] == "AGGAGG"]
    for _, r in named.iterrows():
        ax.annotate(r["kmer"], (r["ratio"], r["orders"]), textcoords="offset points",
                    xytext=(0, 13), ha="center", color=FOCAL,
                    fontsize=mpl.rcParams["legend.fontsize"],
                    arrowprops=dict(arrowstyle="-", color=FOCAL, lw=0.8,
                                    shrinkA=1, shrinkB=4))
    _stagger_labels(ax, other.nlargest(3, "ratio").sort_values("ratio"),
                    META_GREY, side=-1)
    ax.set_ylim(0, max(breadth["orders"].max(), 1) * 1.28)
    ax.set_xlabel("enrichment over a dinucleotide null (×)")
    ax.set_ylabel("taxonomic orders carrying the k-mer")
    ax.set_title("The most enriched k-mers sit in one order;\n"
                 "the ribosome's own motif is spread across the tree")
    ax.legend(loc="upper right")
    ax.margins(0.06)
    fig.tight_layout()
    return fig


def phylum_prediction(by_phylum: pd.DataFrame, components: pd.DataFrame,
                      stratified: pd.DataFrame,
                      named=("Bacteroidota", "Bacillota", "Cyanobacteriota")):
    """A prediction made before the data existed, and the control that matters.

    The predictions in docs/prediction.md were committed before this dataset
    was built, so the three named phyla are marked and the rest are context.
    A less negative score is a weaker ribosome binding site.
    """
    fig, axes = plt.subplots(2, 2, figsize=(PAGE, 7.0),
                             gridspec_kw={"width_ratios": [1.5, 1.0],
                                          "height_ratios": [1.35, 1.0]})
    ax1, ax2, ax3, ax4 = axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]

    table = by_phylum.sort_values("mean", ascending=False, ignore_index=True)
    y = np.arange(len(table))
    # errorbar takes one colour, not a list, so the two groups are drawn apart
    is_named = table["phylum"].isin(named).to_numpy()
    for mask, colour, size in ((~is_named, NULL_GREY, 18), (is_named, FOCAL, 30)):
        if not mask.any():
            continue
        sub = table[mask]
        ax1.errorbar(sub["mean"], y[mask],
                     xerr=[sub["mean"] - sub["ci_low"], sub["ci_high"] - sub["mean"]],
                     fmt="none", ecolor=colour, elinewidth=1.2, capsize=2)
        ax1.scatter(sub["mean"], y[mask], s=size, color=colour, zorder=3)
    ax1.set_yticks(y)
    ax1.set_yticklabels([p if p in named else "" for p in table["phylum"]])
    ax1.axvline(0, color=META_GREY, lw=0.8, ls=":")
    ax1.set_xlabel("mean total score (kcal/mol)  —  lower is a stronger site")
    ax1.set_title(f"Shine–Dalgarno strength across {len(table)} phyla")
    ax1.margins(y=0.02)
    _letter(ax1, "a", dx=-0.30)

    marked = table[table["phylum"].isin(named)]
    ax2.barh(np.arange(len(marked)), marked["median_opening"], color=FOCAL, height=0.5)
    ax2.set_yticks(np.arange(len(marked)))
    ax2.set_yticklabels(marked["phylum"])
    ax2.set_xlabel("cost of opening the site (kcal/mol)")
    ax2.set_title("P4: accessibility")
    ax2.invert_yaxis()
    ax2.margins(x=0.16)
    _letter(ax2, "b", dx=-0.52)

    for phylum, colour, marker in (("Bacillota", FOCAL, "o"),
                                   ("Bacteroidota", REGIME_COLOUR["dereplicated"], "s")):
        sub = stratified[stratified["phylum"] == phylum]
        ax3.plot(np.arange(len(sub)), sub["median"], marker + "-", color=colour,
                 ms=5, lw=1.6, label=phylum)
    labels = list(stratified[stratified["phylum"] == "Bacillota"]["gc_bin"])
    ax3.set_xticks(np.arange(len(labels)))
    ax3.set_xticklabels(labels, fontsize=mpl.rcParams["xtick.labelsize"])
    ax3.axhline(0, color=META_GREY, lw=0.8, ls=":")
    ax3.set_xlabel("window GC")
    ax3.set_ylabel("median total score")
    ax3.set_title("The gap is not GC: it holds in every stratum")
    ax3.legend(loc="center left")
    ax3.margins(0.06)
    _letter(ax3, "c", dx=-0.22)

    comp = components.copy()
    bottom = 0.0
    for _, row in comp.iterrows():
        colour = (FOCAL if row["level"] == "phylum"
                  else REGIME_COLOUR["dereplicated"] if row["level"] == "order"
                  else NULL_GREY)
        ax4.bar([0], [row["share"]], bottom=bottom, color=colour, width=0.45)
        if row["share"] > 0.05:
            ax4.text(0, bottom + row["share"] / 2,
                     f"{row['level'].split(' ')[0]}  {100 * row['share']:.0f}%",
                     ha="center", va="center", color="white",
                     fontsize=mpl.rcParams["legend.fontsize"])
        bottom += row["share"]
    ax4.set_xticks([])
    ax4.set_xlim(-0.6, 0.6)
    ax4.set_ylim(0, 1)
    ax4.set_ylabel("share of variance")
    ax4.set_title("P1: where it sits")
    _letter(ax4, "d", dx=-0.52)
    fig.tight_layout()
    return fig


def three_checks(antisd: pd.DataFrame, ribosomal: pd.DataFrame,
                 by_codon: pd.DataFrame):
    """Three checks: the scoring assumption, a functional test, and a free one.

    Panel a asks whether scoring every genome against E. coli's 16S tail
    invented the phylum differences.  Panel b asks whether the score tracks
    anything functional.  Panel c tests a second prediction from the same paper.
    """
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(PAGE, 2.9))

    lo = min(antisd["ecoli_tail"].min(), antisd["own_tail"].min()) - 0.4
    hi = max(antisd["ecoli_tail"].max(), antisd["own_tail"].max()) + 0.4
    ax1.plot([lo, hi], [lo, hi], ":", color=META_GREY, lw=1.0)
    named = antisd["phylum"].isin(["Bacteroidota", "Bacillota"])
    ax1.scatter(antisd.loc[~named, "ecoli_tail"], antisd.loc[~named, "own_tail"],
                s=18, color=NULL_GREY, alpha=0.7, lw=0)
    ax1.scatter(antisd.loc[named, "ecoli_tail"], antisd.loc[named, "own_tail"],
                s=34, color=FOCAL, lw=0)
    # label away from the diagonal and from the panel edges, which the two
    # marked phyla sit close to
    for _, row in antisd[named].iterrows():
        towards_middle = 1 if row["ecoli_tail"] < (lo + hi) / 2 else -1
        ax1.annotate(row["phylum"], (row["ecoli_tail"], row["own_tail"]),
                     textcoords="offset points",
                     xytext=(10 * towards_middle, -4 * towards_middle),
                     ha="left" if towards_middle > 0 else "right",
                     va="center", color=FOCAL,
                     fontsize=mpl.rcParams["legend.fontsize"])
    ax1.set_xlabel("scored with E. coli's 16S tail")
    ax1.set_ylabel("scored with each genome's own")
    ax1.set_title("The ranking is not an artefact\nof one species' ribosome")
    ax1.set_xlim(lo, hi); ax1.set_ylim(lo, hi)
    _letter(ax1, "a", dx=-0.30)

    order = np.argsort(ribosomal["difference"].to_numpy())
    diffs = ribosomal["difference"].to_numpy()[order]
    colours = [FOCAL if d < 0 else NULL_GREY for d in diffs]
    ax2.bar(np.arange(len(diffs)), diffs, color=colours, width=0.9)
    ax2.axhline(0, color=META_GREY, lw=0.8)
    ax2.set_xticks([])
    ax2.set_xlabel(f"{len(diffs)} genomes")
    ax2.set_ylabel("ribosomal minus other\n(kcal/mol)")
    ax2.set_title("Ribosomal protein genes pair\nbetter than their own genome")
    ax2.margins(x=0.02)
    _letter(ax2, "b", dx=-0.34)

    codons = by_codon.reindex(["ATG", "GTG", "TTG"]).dropna()
    ax3.bar(np.arange(len(codons)), codons["mean"], color=FOCAL, width=0.6)
    ax3.set_xticks(np.arange(len(codons)))
    ax3.set_xticklabels(codons.index)
    ax3.axhline(0, color=META_GREY, lw=0.8)
    ax3.set_xlabel("start codon")
    ax3.set_ylabel("mean total score")
    ax3.set_title("ATG beats GTG — but not TTG")
    # the bars run downwards, so the counts go at the far end of each bar
    for i, (value, n) in enumerate(zip(codons["mean"], codons["n"])):
        ax3.annotate(f"n={int(n):,}", (i, value), textcoords="offset points",
                     xytext=(0, -3), ha="center", va="top", color=META_GREY,
                     fontsize=mpl.rcParams["legend.fontsize"])
    ax3.margins(y=0.22)
    _letter(ax3, "c", dx=-0.38)
    fig.tight_layout()
    return fig
