"""Fig. 2: mass at which the string breaks, and change of the plaquette there, against the coupling."""
import numpy as np

from common import GRAY, NAMES, STYLES, plt, read, save


def crossings(largest):
    """Rows of the couplings with a level crossing above m = 0."""
    return [r for r in read("transitions.csv") if r["twice_largest_spin"] == largest and not np.isnan(r["crossing_mass"])]


def change(row):
    """Relative change of the size of the magnetic energy when the intact string replaces the broken one."""
    return row["plaquette_even"] / row["plaquette_odd"] - 1


def main():
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9), layout="constrained")
    for largest, style in STYLES.items():
        rows = crossings(largest)
        axes[0].plot([r["g"] for r in rows], [r["crossing_mass"] for r in rows], label=NAMES[largest], **style)
        rows = [r for r in rows if r["g"] <= 1.42]
        axes[1].plot([r["g"] for r in rows], [100 * change(r) for r in rows], **style)
    for ax in axes:
        ax.axvline(1.138, color=GRAY, lw=0.7, ls=(0, (1, 1.5)), zorder=0)
        ax.set_xlabel("Coupling $g$")
    axes[0].text(1.15, 1.42, "Figs. 2 and 4 of\nthe experiment", va="top")
    axes[0].set(xlim=(0.5, 2), ylim=(0, 1.5), ylabel="Mass at the level crossing")
    axes[1].axhline(0, color=GRAY, lw=0.6, zorder=0)
    axes[1].set(xlim=(0.5, 1.4), ylim=(-58, 38), ylabel="Change of the size of $\\langle H_B\\rangle$ (%)")
    axes[1].text(0.52, 5, "grows at the crossing, as for Z$_2$")
    axes[1].text(0.52, -56, "falls, the criterion of the paper for SU(2)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside upper left", ncols=4, columnspacing=1.6)
    save(fig, "fig2")


if __name__ == "__main__":
    main()
