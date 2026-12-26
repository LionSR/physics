"""Fig. 3: weighted sum of the five shortest correlations against temperature, and the lower limit for mixtures of Gaussian states."""
import numpy as np

from bound import BOUND
from common import GRAY, INK, plt, read, save

CLASSES = (0.03, dict(fmt="o", mfc=INK), "Doping below 3%"), (0.08, dict(fmt="s", mfc="0.72"), "3 to 8%"), (1, dict(fmt="^", mfc="white"), "Above 8%")
"""Largest doping of every group of data sets, its symbol and its name."""


def main():
    rows = read("bounds.csv")
    fig, ax = plt.subplots(figsize=(5.2, 3.1), layout="constrained")
    lowest = 0.0
    for limit, style, name in CLASSES:
        x, y, error = np.transpose([(r["T"], r["B"], r["width"]) for r in rows if lowest <= abs(r["delta"]) < limit])
        ax.errorbar(x, y, yerr=error, ms=3.8, color=INK, ecolor=GRAY, elinewidth=0.7, label=name, **style)
        lowest = limit
    ax.axhline(BOUND, color=INK, lw=0.9)
    ax.axhspan(-1, BOUND, color="0.92", zorder=0)
    ax.text(0.985, BOUND - 0.01, "Excluded for mixtures of Gaussian states", ha="right", va="top")
    ax.set(xlabel="Temperature $T/t$", ylabel="Weighted sum $B$ of five correlations", xlim=(0.17, 1.0), ylim=(-0.58, 0.0))
    fig.legend(*ax.get_legend_handles_labels(), loc="outside upper left", ncols=3)
    save(fig, "fig3")


if __name__ == "__main__":
    main()
