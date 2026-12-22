"""Draw the adjusted cohort contrasts (Figure 2) or the EC contrasts (Figure S2)."""
import argparse
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

OUT = Path("results")
ALPHA = 0.05
COHORT = {"ART": "#B3263E", "EC": "#0D4E6D", "PWoH": "#A99F57",
          "Not significant": "#B8C0C4"}
PATTERN = {"Increasing": "#2E7D32", "Nonmonotonic": "#7651A6", "Decreasing": "#C98225"}
INK = "#263746"

# Label offsets in points, in order of adjusted P value and then assay name.
# The marker positions and the identities of the labeled assays come from the data.
OFFSETS = {
    "EC_minus_PWoH": [(7, 10), (14, 7), (-10, 12), (-9, 18), (14, 10),
                      (25, -3), (-15, 5), (-4, -9), (-17, 0), (15, 2)],
    "ART_minus_PWoH": [(-1, 10), (14, 5), (-12, 10), (-16, 3), (-16, -10),
                       (1, 18), (-2, -12), (24, 6), (-11, -8), (14, -6)],
    "ART_minus_EC": [(-14, 14), (14, 9), (23, 1), (25, 8), (-20, 9),
                     (45, -1), (-28, 2), (-6, -10), (24, -9), (-23, -6)],
    "A": [(5, 24), (-65, 10), (-56, 25), (-15, 37), (-30, 55), (56, 30),
          (60, 49), (-10, 74), (-57, 44), (50, 15), (-41, -4), (40, -4)],
    "B": [(34, 22), (-14, 33), (-56, 54), (57, 30), (-81, 17), (-61, 36),
          (1, 19), (25, 8), (-7, 12), (-43, 4), (66, -4), (-48, -10)],
    "C": [(37, 17), (-1, 33), (-23, 39), (-79, 18), (49, -14), (-58, -8),
          (16, 16), (47, 3), (-88, 3), (-52, 20), (-60, 44), (-65, -24)],
    "D": [(9, 13), (-27, 12), (-40, 21), (-28, 10), (-10, 19), (15, -7),
          (-56, 8), (1, 15), (-9, 27), (-55, -4), (-90, -16), (3, -14)],
}


def volcano(ax, data, key):
    """Plot all tests, drawing significant points above nonsignificant ones."""
    subgroup = len(key) == 1
    records = data.sort_values(["q", "Assay"])
    for significant in (False, True):
        points = records.loc[(records.q < ALPHA) == significant]
        if subgroup:
            colors = "#A4123F" if significant else "#B8B8B8"
        elif significant:
            first, second = key.split("_minus_")
            colors = np.where(points.effect > 0, COHORT[first], COHORT[second])
        else:
            colors = COHORT["Not significant"]
        ax.scatter(points.effect, -np.log10(points.q), c=colors, s=30 if subgroup else 17,
                   linewidths=0, zorder=2, alpha=0.93)

    ax.axhline(-np.log10(ALPHA), color="#70777B", ls=":" if subgroup else "--", lw=0.8)
    for x in ([-0.25, 0.25] if subgroup else [0]):
        ax.axvline(x, color="#70777B", ls=":" if subgroup else "-", lw=0.75)
    labels = records.head(len(OFFSETS[key]))
    for row, offset in zip(labels.itertuples(), OFFSETS[key]):
        ax.annotate(row.Assay, (row.effect, -np.log10(row.q)), xytext=offset,
                    textcoords="offset points", ha="center", va="center",
                    fontsize=10 if subgroup else 8, color="black" if subgroup else INK,
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.4, alpha=0.95),
                    arrowprops=dict(arrowstyle="-", lw=0.55, color="#818689",
                                    shrinkA=1, shrinkB=3), zorder=3)


def cohort_heatmap(fig):
    d = pd.read_csv(OUT / "cohort_effects.csv")
    pattern = "point_estimate_pattern"
    d[pattern] = pd.Categorical(d[pattern], categories=list(PATTERN), ordered=True)
    d = d.sort_values([pattern, "overall_cohort_BH_q_368", "Assay"])
    counts = d[pattern].value_counts(sort=False)

    # At fixed age and gender, subtract the unweighted mean across the three cohorts.
    values = np.array([np.zeros(len(d)), d.EC_minus_PWoH_effect, d.ART_minus_PWoH_effect])
    values -= values.mean(axis=0)
    cohorts = ["PWoH", "EC", "ART"]
    d[cohorts] = values.T
    d[["Assay", pattern, "overall_cohort_BH_q_368", *cohorts]].to_csv(
        OUT / "Figure_2A_centered_NPX.csv", index=False)

    heat = fig.add_axes([0.055, 0.733, 0.59, 0.177])
    limit = abs(values).max()
    cmap = LinearSegmentedColormap.from_list("NPX", ["#365F7B", "#F7F6F2", "#A94D58"])
    tiles = heat.pcolormesh(values, cmap=cmap, vmin=-limit, vmax=limit)
    heat.set(xticks=[], yticks=np.arange(3) + 0.5, yticklabels=cohorts, ylim=(3, 0))
    heat.spines[:].set_visible(False)
    heat.tick_params(length=0, labelsize=10)
    for y in (1, 2):
        heat.axhline(y, color="white", lw=2)
    for label, count, right in zip(counts.index, counts, counts.cumsum()):
        left = right - count
        color = PATTERN[label]
        heat.plot([left, left, right, right], [0, -0.17, -0.17, 0], color=color,
                  lw=1.6, clip_on=False)
        narrow = count < len(d) * 0.12
        heat.text(right if narrow else (left + right) / 2, -0.43, label,
                  ha="right" if narrow else "center", va="center", color=color,
                  size=8.5, weight="bold", clip_on=False)
    bar = fig.colorbar(tiles, cax=fig.add_axes([0.675, 0.747, 0.014, 0.15]),
                       ticks=[-limit, 0, limit], format="%.2g")
    bar.ax.set_title("Centered NPX", size=9, pad=7)
    bar.outline.set_visible(False)
    bar.ax.tick_params(length=2, labelsize=8)

    chart = fig.add_axes([0.815, 0.731, 0.152, 0.24])
    bars = chart.barh(counts.index, counts, color=list(PATTERN.values()), height=0.61)
    chart.invert_yaxis()
    chart.bar_label(bars, padding=4, weight="bold", size=9)
    chart.set(xlim=(0, counts.max() * 1.2), xticks=[0, 100, 200], xlabel="Protein analytes (n)")
    chart.spines[:].set_visible(False)
    chart.set_axisbelow(True)
    chart.tick_params(length=0, labelsize=9)
    chart.grid(axis="x", color="#E4E8EA", lw=0.6)


def figure_2():
    data = pd.read_csv(OUT / "Supplementary_Data_1.csv").rename(
        columns={"effect_NPX": "effect", "BH_all_1104_contrasts": "q"})
    fig = plt.figure(figsize=(16, 8))
    fig.text(0.02, 0.95, "A", weight="bold", size=16)
    cohort_heatmap(fig)

    contrasts = ["EC_minus_PWoH", "ART_minus_PWoH", "ART_minus_EC"]
    for i, key in enumerate(contrasts):
        left = 0.055 + 0.315 * i
        ax = fig.add_axes([left, 0.13, 0.293, 0.505])
        ax.set(xlim=(-0.75, 4.12), ylim=(0, 14), xticks=range(5), yticks=[0, 4, 8, 12])
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#839199")
        ax.set_title(key.replace("_minus_", " vs "), size=11, weight="bold", pad=9)
        fig.text(left - 0.035, 0.652, "BCD"[i], weight="bold", size=16)
        volcano(ax, data[data.contrast == key], key)
        if i == 0:
            ax.set_ylabel("−log₁₀(BH-adjusted P)", size=11, labelpad=10)
        if i == 1:
            ax.set_xlabel("Adjusted difference in NPX (log₂ scale)", size=11)
    handles = [Line2D([], [], linestyle="none", label="Higher abundance in")]
    handles += [Line2D([], [], marker="o", color=color, linestyle="none", markersize=5,
                       label=name) for name, color in COHORT.items()]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False,
               handletextpad=0.2, columnspacing=1.4, bbox_to_anchor=(0.5, 0.008))
    return fig


def figure_s2():
    data = pd.read_csv(OUT / "Supplementary_Data_2.csv")
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 8.6))
    fig.subplots_adjust(left=0.09, right=0.97, top=0.95, bottom=0.135, wspace=0.11, hspace=0.22)
    for panel, ax in zip("ABCD", axes.flat):
        ax.set(xlim=(-4.4, 4.4), ylim=(-0.35, 7.35), xticks=range(-4, 5, 2), yticks=range(0, 7, 2))
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(color="#DDDDDD", linewidth=0.5)
        ax.text(-0.055, 1.045, panel, transform=ax.transAxes, size=15, weight="bold")
        volcano(ax, data[data.Panel == panel], panel)
    fig.supylabel("−log₁₀(BH-adjusted P)", x=0.016, size=13)
    fig.supxlabel("Difference in NPX (log₂ scale)\nOther ECs minus selected ECs", y=0.019, size=13)
    return fig


@mpl.rc_context()
def render(target):
    mpl.rcParams.update({"font.family": ["Liberation Sans", "DejaVu Sans"],
                         "pdf.fonttype": 42, "font.size": 10})
    if target == "2":
        mpl.rcParams.update({"text.color": INK, "axes.labelcolor": INK,
                             "xtick.color": INK, "ytick.color": INK})
    figure = figure_2() if target == "2" else figure_s2()
    figure.savefig(OUT / f"Figure_{target}.pdf")
    plt.close(figure)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("figure", choices=["2", "S2"])
    target = cli.parse_args().figure
    render(target)
