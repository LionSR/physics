"""Figure S5: scaled correlations of uniform chains, and their crossings."""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from common import BLUE, GOLD, GRAY, INK, PLUM, RUST, read, save
from theories import table
from uniform_crossings import crossings, curve, lowest

SIZES = {6: GOLD, 10: RUST, 16: PLUM, 30: BLUE}
DASHED = (0, (4, 1.6))


def main():
    rows = read("qpt_uniform_scaling.csv")
    best = lowest(rows)
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.9), layout="constrained")
    for n, colour in SIZES.items():
        published = table("published_ground_states.csv", "g_over_gc", "C_scaled", figure="S5d", n_ions=n)
        axes[0].plot(*curve(best, n), color=colour, lw=1.2, label=f"{n} ions")
        axes[1].plot(*curve(best, n, low=0.96, high=1.08), "o-", color=colour, ms=2.6, lw=1)
        for ax in axes[:2]:
            ax.plot(*published, color=colour, lw=1, ls=DASHED)
    axes[0].set(xlim=(0.6, 1.62), ylim=(0, 2.15), ylabel=r"scaled correlation $N^{1/4}C$", title="a   central ions")
    axes[1].set(xlim=(0.965, 1.075), ylim=(0.03, 1.1), yscale="log", title="b   near the transition")
    for ax in axes[:2]:
        ax.set_xlabel(r"coupling $g/g_c$")
    axes[0].legend(loc="upper left")
    axes[1].legend(handles=[Line2D([], [], color=INK, lw=1, marker="o", ms=2.6, label="variational state"), Line2D([], [], color=INK, lw=1, ls=DASHED, label="published DMRG")], loc="upper left")
    lower, even = crossings(best), crossings(lowest([r for r in rows if r["branch"] == "z2_sym"]))
    at = [np.sqrt(r["n_small"] * r["n_large"]) for r in lower]
    axes[2].plot(at, [r["C_center"] for r in lower], "o-", color=INK, ms=3.5, lw=0.8, label="central ions")
    axes[2].plot(at, [r["C_center"] for r in even], "o--", color=GRAY, ms=3.2, lw=0.8, mfc="white", label="first solution only")
    axes[2].plot(at, [r["C_half"] for r in lower], "s:", color=RUST, ms=3.2, lw=0.8, label="half chain")
    axes[2].set(xscale="log", xticks=(7, 10, 15, 20, 27), xticklabels=("7", "10", "15", "20", "27"), ylim=(1.02, 1.08), xlabel="ions (geometric mean of the pair)", ylabel="crossing $g/g_c$", title="c   crossings")
    axes[2].xaxis.set_minor_formatter(plt.NullFormatter())
    axes[2].legend(loc="upper right")
    save(fig, "figS5")


if __name__ == "__main__":
    main()
