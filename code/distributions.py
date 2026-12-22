"""Plot the complete cases and statistical comparisons exported by R."""
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde


OUT = Path("results")
NAVY, TEAL, RED = "#053C5E", "#009E73", "#B3263E"
# Axis labels and tick spacing in panel order.
PANELS = {
    "1": [("log₁₀ intact HIV DNA\n(adjusted)", 1), ("CD4 count (adjusted)", 500),
          ("CD4:CD8 ratio (adjusted)", 1), ("Days since HIV\ndiagnosis (adjusted)", 2500)],
    "4": [("log₁₀ intact HIV DNA\nper 10⁶ PBMCs", 1), ("log₁₀ total HIV bands\nper 10⁶ PBMCs", 2),
          ("Days since HIV diagnosis", 5000), ("CD4:CD8 ratio", 1)],
    "5": [("IL1B NPX", 4), ("BID NPX", 2), ("SCRN1 NPX", 1)],
    "S1": [("CD4 count (cells/µL)", 500)],
    "S3": [None, ("HCLS1 NPX", 1)],
}


def density(x):
    """Trim the Gaussian density to the data range, with R's nrd0 bandwidth."""
    sd = x.std(ddof=1)
    iqr = np.ptp(np.quantile(x, [.25, .75]))
    scale = min(sd, iqr / 1.34) if iqr > 0 else sd
    width = 0.9 * scale * len(x) ** (-0.2)
    y = np.linspace(x.min(), x.max(), 512)
    return y, gaussian_kde(x, bw_method=width / sd)(y)


def significance(p):
    # In Figure 5 the R analysis passes BH-adjusted P values.
    for threshold, stars in [(1e-4, "****"), (1e-3, "***"), (.01, "**"), (.05, "*")]:
        if p < threshold:
            return stars
    return "ns"


def distribution(ax, data, figure, label, step, rng, cutoff=None):
    colors = (NAVY, RED) if figure == "1" else (TEAL, NAVY)
    names = ("EC", "ART") if figure == "1" else ("PWoH-like ECs", "Typical ECs")
    groups = [data.loc[data.group == i, "value"].to_numpy() for i in (1, 2)]
    if any(len(x) < 2 or not np.isfinite(x).all() or np.ptp(x) == 0 for x in groups):
        raise ValueError(f"Invalid values for {label}")
    curves = [density(x) for x in groups]
    peak = max(d.max() for _, d in curves)
    line = dict(color="#393939", linewidth=.8)
    for i, (x, color, (y, d)) in enumerate(zip(groups, colors, curves)):
        half = .43 * d / peak
        ax.fill_betweenx(y, i - half, i + half, facecolor="none", edgecolor="#555555", lw=.8)
        ax.boxplot(x, positions=[i], widths=.17, whis=1.5, showcaps=False, showfliers=False,
                   boxprops=line, whiskerprops=line, medianprops=dict(color="#222222", lw=1.3),
                   manage_ticks=False)
        jitter = rng.uniform(-.1, .1, len(x))
        ax.scatter(i + jitter, x, color=color, s=13 if figure in ("5", "S3") else 10,
                   alpha=.8 if figure in ("5", "S3") else .55, lw=0, zorder=3)
        center = np.mean(x) if figure in ("5", "S3") else np.median(x)
        ax.scatter(i, center, color="black" if figure == "1" else RED, s=32,
                   edgecolor="white", linewidth=.65, zorder=4)

    lo, hi = data.value.min(), data.value.max()
    span = hi - lo
    if cutoff is None:
        if data.p.nunique() != 1 or not data.p.between(0, 1).all():
            raise ValueError(f"Expected one probability for {label}")
        h = hi + .14 * span
        ax.plot([0, 0, 1, 1], [h - .045 * span, h, h, h - .045 * span], **line)
        ax.text(.5, h + .01 * span, significance(data.p.iloc[0]), ha="center", va="bottom")
        ax.set_ylim(lo - .06 * span, hi + .30 * span)
    else:
        ax.axhline(cutoff, color="#555555", ls=(0, (5, 5)), lw=.85)
        ax.annotate("OneR", (.67, cutoff), xytext=(0, -5), textcoords="offset points",
                    va="top", ha="center")
        ax.set_ylim(lo - .06 * span, hi + .06 * span)
    ax.set_xlim(-.6, 1.6)
    ax.set_xticks([0, 1], [f"{name}\n(n = {len(x)})" for name, x in zip(names, groups)])
    ax.yaxis.set_major_locator(MultipleLocator(step))
    ax.set_ylabel(label)


def roc(ax, row):
    """OneR returns binary classifications with one interior ROC point."""
    fpr = row.fp / (row.fp + row.tn)
    tpr = row.tp / (row.tp + row.fn)
    if not np.isclose(row.AUROC, (1 + tpr - fpr) / 2):
        raise ValueError("OneR AUROC and held-out classifications disagree")
    ax.plot([0, 1], [0, 1], ":", color="#888888", lw=1)
    ax.plot([0, fpr, 1], [0, tpr, 1], "-o", color="#A49966", lw=1.6, ms=4)
    ax.set(xlabel="False positive rate", ylabel="True positive rate",
           xticks=[0, .5, 1], yticks=[0, .5, 1], aspect="equal")


def plot(figure):
    values = pd.read_csv(OUT / f"Figure_{figure}_values.csv")
    panels = PANELS[figure]
    one = pd.read_csv(OUT / "OneR.csv").iloc[0] if figure == "S3" else None
    rng = np.random.default_rng(42)
    plt.rcParams.update({"font.sans-serif": ["Liberation Sans", "Arial", "DejaVu Sans"],
                         "font.size": 10.5,
                         "axes.labelsize": 11.5, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": .75, "pdf.fonttype": 42})
    rows, cols = (2 if len(panels) > 2 else 1), (2 if len(panels) > 1 else 1)
    fig, axes = plt.subplots(rows, cols, figsize=(3.6 * cols, 3.55 * rows), squeeze=False)
    fig.subplots_adjust(left=.145 * 2 / cols, right=.985, top=1 - .10 / rows, bottom=.17 / rows,
                        wspace=.52, hspace=.49)
    for letter, ax, spec in zip("ABCD", axes.flat, panels):
        if spec is None:
            roc(ax, one)
        else:
            distribution(ax, values.loc[values.panel == letter], figure, *spec, rng,
                         cutoff=one.cutoff if one is not None else None)
        ax.text(0, 1.045, letter, transform=ax.transAxes, fontsize=14, weight="bold", va="bottom")
    if len(panels) == 3:
        axes[1, 1].remove()
    fig.savefig(OUT / f"Figure_{figure}.pdf", bbox_inches="tight", pad_inches=.08)
    plt.close(fig)


if __name__ == "__main__":
    plot(sys.argv[1])
