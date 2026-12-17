"""Render the report and standalone figures from saved tables, without refitting."""
import json
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

from .common import OUT

INK, TEXT, MUTED = "#102e43", "#24455a", "#506b7c"
UP, DOWN, GREY, LIGHT = "#00796f", "#b84b26", "#93aab6", "#e2eaed"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.labelcolor": TEXT,
                     "text.color": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#bed0d8", "axes.labelpad": 7})


def table(name):
    return pd.read_csv(OUT / (name + ".tsv"), sep="\t")


def info(name):
    return json.loads((OUT / (name + ".json")).read_text())


def save(fig, name):
    fig.savefig(OUT / (name + ".png"), dpi=165, facecolor="white", metadata={"Software": None})
    plt.close(fig)


def grid(ax):
    ax.grid(color=LIGHT, linewidth=.7)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, pad=6, labelsize=9)


def pca(ax):
    data = table("pca_scores")
    v = info("pca")["variance_fraction"]
    grid(ax)
    ax.axvline(0, color=GREY, lw=1, ls=":")
    for donor, samples in data.groupby("donor"):
        points = samples.set_index("condition").loc[["untrt", "trt"], ["PC1", "PC2"]]
        a, b = points.to_numpy()
        ax.annotate("", b, a, arrowprops=dict(arrowstyle="->", shrinkA=5, shrinkB=7,
                                               color="#7695a2", lw=1.35))
        ax.scatter(*a, s=63, ec=INK, fc="white", lw=1.7, zorder=3)
        ax.scatter(*b, s=60, marker="D", color=UP, zorder=3)
        ax.annotate(donor, a, xytext=(0, 10), textcoords="offset points",
                    ha="center", weight="medium", fontsize=8.5)
    ax.margins(x=.15, y=.19)
    ax.set_xlabel(f"PC1  ({v[0]:.1%})")
    ax.set_ylabel(f"PC2  ({v[1]:.1%})")
    handles = [Line2D([], [], color=INK, marker="o", mfc="white", ls="", label="Untreated"),
               Line2D([], [], color=UP, marker="D", ls="", label="Dexamethasone")]
    ax.legend(handles=handles, loc="center", bbox_to_anchor=(.56, .38),
              frameon=False, ncol=2, fontsize=9, columnspacing=1.4, handlelength=.9)


def volcano(ax):
    data = table("differential").dropna(subset=["padj"])
    conf = info("model")["thresholds"]
    x, y = data.log2FoldChange, -np.log10(data.padj.clip(lower=np.finfo(float).tiny))
    grid(ax)
    cutoff = conf["min_abs_log2fc"]
    for threshold in (-cutoff, cutoff):
        ax.axvline(threshold, color=MUTED, ls=(0, (3, 3)), lw=.8)
    ax.axhline(-np.log10(conf["alpha"]), color=MUTED, ls="--", lw=.85)
    marked = data.large_significant.eq(1)
    for mask, color, size, opacity in [(~marked, GREY, 6, .45), (marked & x.lt(0), DOWN, 9, .76),
                                       (marked & x.gt(0), UP, 9, .76)]:
        ax.scatter(x[mask], y[mask], s=size, c=color, linewidths=0, alpha=opacity)
    for gene, offset in [("SPARCL1", (17, -3)), ("VCAM1", (-4, 15)), ("CRISPLD2", (35, 9))]:
        for i in data.index[data.symbol == gene]:
            ax.annotate(gene, (x[i], y[i]), xytext=offset, textcoords="offset points",
                        fontsize=8.5, weight="bold", ha="center" if offset[0] < 0 else "left",
                        arrowprops={"arrowstyle": "-", "color": INK, "lw": .8},
                        bbox={"boxstyle": "round,pad=.1", "facecolor": "white", "lw": 0})
    ax.set_xlim(min(-5.7, x.min() - .5), max(7.8, x.max() + .5))
    ax.set_ylim(-2, max(10, y.max() * 1.12))
    ax.set_xlabel("log₂ fold change  (treated / untreated)")
    ax.set_ylabel("−log₁₀ adjusted P")


def pathways(ax):
    """Report the strongest normalized scores among passing sets in each direction."""
    data = table("gsea").query("significant == 1")
    selected = pd.concat([data[data.NES > 0].nlargest(3, "NES"),
                          data[data.NES < 0].nsmallest(3, "NES")])
    n = len(selected)
    ax.axis("off")
    ax.set(xlim=(0, 1), ylim=(-.6, max(n, 1) + .7))
    for x, label, align in [(0, "WIKIPATHWAYS", "left"), (.66, "NORMALIZED ENRICHMENT", "center"),
                             (.878, "NES", "right"), (.995, "FDR q", "right")]:
        ax.text(x, n + .24, label, ha=align, va="center", size=9, weight="bold", color=MUTED)
    if not n:
        ax.text(.5, 0, "No gene sets passed the configured FDR cutoff.", ha="center")
        return
    scale = .145 / selected.NES.abs().max()
    for i, row in enumerate(selected.itertuples()):
        y = n - 1 - i
        color = UP if row.NES > 0 else DOWN
        ax.axhline(y + .5, color=LIGHT, lw=.9)
        ax.text(0, y, row.wp_id, va="center", fontsize=9, color=MUTED)
        title = textwrap.shorten(row.name, width=59, placeholder="…")
        ax.text(.078, y, title, va="center", fontsize=10)
        ax.barh(y, scale * row.NES, height=.45, left=.66, color=color)
        ax.text(.878, y, f"{row.NES:+.2f}", ha="right", va="center", color=color, weight="bold")
        q = f"{row.fdr:.4f}" if row.fdr >= .0001 else "<0.0001"
        ax.text(.995, y, q, ha="right", va="center", color=TEXT)
    ax.plot([.66, .66], [-.45, n - .5], color=GREY, lw=.9)


def curves():
    """Use tick marks to show where pathway members fall in the ranked genes."""
    data, stats = table("curves"), table("gsea").set_index("wp_id")
    keys = [col for col in data if col.startswith("WP") and not col.endswith("_hit")]
    fig, axes = plt.subplots(len(keys), 1, figsize=(10.4, 7.7), squeeze=False)
    fig.subplots_adjust(top=.82, bottom=.115, left=.10, right=.96, hspace=.63)
    fig.text(.06, .927, "Running enrichment scores", weight="bold", size=20)
    fig.text(.06, .883, "Largest and smallest NES among tested sets. Each tick marks a gene in the set.",
             color=MUTED, size=11)
    for ax, key in zip(axes[:, 0], keys):
        row = stats.loc[key]
        color = UP if row.NES > 0 else DOWN
        grid(ax)
        ax.axhline(0, color=GREY, lw=1)
        ax.plot(data["rank"], data[key], color=color, lw=1.7)
        hits = data.loc[data[key + "_hit"].eq(1), "rank"]
        ax.vlines(hits, .02, .09, color=color, transform=ax.get_xaxis_transform(), lw=1)
        ax.margins(x=0, y=.18)
        ax.set_ylabel("Running ES")
        ax.set_title(f"{key}   {row['name']}", loc="left", fontsize=10.5, weight="bold", pad=9)
        ax.set_title(f"NES {row.NES:+.2f}", color=color, loc="right", fontsize=10.5, pad=9)
    axes[-1, 0].set_xlabel("Rank by signed Wald statistic     ·     higher expression after treatment on the left")
    save(fig, "curves")


def section(fig, x, y, title, note):
    fig.text(x, y, title, weight="bold", size=14.5)
    fig.text(x, y - .025, note, color=MUTED, size=10)


def main():
    model, p, g = info("model"), info("pca"), info("gsea")
    both, cut = model["large_significant"], model["thresholds"]
    p_note = f"Blind VST  ·  {p['top_variable']:,} most variable genes  ·  one arrow per donor"
    v_note = (f"{both['down']:,} lower  /  {both['up']:,} higher     "
              f"BH P < {cut['alpha']:g} and |log₂ FC| ≥ {cut['min_abs_log2fc']:g}")
    g_note = (f"{g['positive']} positive and {g['negative']} negative sets at FDR < {g['settings']['fdr']:g}"
              f"    ·    Up to three per direction, ranked by absolute NES    ·    "
              f"{g['settings']['permutations']:,} permutations")
    panels = [(pca, "Matched sample PCA", p_note), (volcano, "Paired differential expression", v_note),
              (pathways, "Enrichment by signed Wald statistic", g_note)]
    for draw, title, note in panels:
        wide = draw == pathways
        fig = plt.figure(figsize=(13, 5.4) if wide else (8, 6.1))
        fig.text(.06, .90, title, size=18, weight="bold")
        fig.text(.06, .835, note, color=MUTED, size=11)
        draw(fig.add_axes([.055, .08, .89, .68] if wide else [.125, .145, .81, .61]))
        save(fig, draw.__name__)
    curves()

    fig = plt.figure(figsize=(13, 11.5))
    fig.text(.055, .951, "AIRWAY PAIRS     /     GSE52778                                           "
             "HUMAN AIRWAY SMOOTH MUSCLE     •     4 DONORS     /     8 SAMPLES",
             size=10.5, color=UP, weight="bold")
    fig.text(.052, .898, "Expression changes after dexamethasone treatment", size=23, weight="bold")
    fig.add_artist(Rectangle((.05, .777), .90, .088, color="#edf4f5", lw=0, zorder=-1))
    stats = [(f"{model['tested']:,}", "genes tested"),
             (f"{model['significant']['total']:,}", f"BH-adjusted P < {cut['alpha']:g}"),
             (f"{both['total']:,}", f"also |log₂ FC| ≥ {cut['min_abs_log2fc']:g}"),
             (f"{model['overlap']['total']} / {model['screen_both']}", "screen hits meeting both"),
             (f"{g['significant']} / {g['tested']}", f"sets at FDR < {g['settings']['fdr']:g}")]
    for x, (value, label) in zip([.067, .218, .403, .578, .797], stats):
        fig.text(x, .818, value, size=18, weight="bold", color=INK)
        fig.text(x, .794, label, size=9.7, color=TEXT)
    section(fig, .055, .734, "A    Matched sample PCA", p_note)
    section(fig, .531, .734, "B    Paired differential expression", v_note)
    pca(fig.add_axes([.10, .444, .36, .237]))
    volcano(fig.add_axes([.58, .444, .36, .237]))
    section(fig, .055, .348, "C    Gene sets at the extremes of the ranked list", g_note)
    pathways(fig.add_axes([.055, .078, .89, .224]))
    fig.text(.055, .038, "Shared gene sets describe positions in this ranking. Their names do not establish "
             "exposures, diagnoses or pathway activity.", size=10, color=MUTED)
    save(fig, "overview")


if __name__ == "__main__":
    main()
