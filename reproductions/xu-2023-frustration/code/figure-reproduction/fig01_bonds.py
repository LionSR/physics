"""Fig. 1: spin correlations of three bonds between the square and the triangular lattice, measured and in both theories."""
import numpy as np

from common import BLUE, GRAY, INK, RUST, plt, read, save
from compare import PARAMETERS, THEORIES

BONDS = {(1, 1): "Diagonal neighbours (1,1)", (1, 0): "Axial neighbours (1,0)", (2, 1): "Displacement (2,1)"}
LABELS = {"longitudinal": "Mixture of Gaussian states, fixed spin axis", "rotated": "Mixture of Gaussian states, averaged over all axes"}
STYLES = {
    "longitudinal": dict(color=RUST, lw=1.0, ls=(0, (5, 2)), marker="^", ms=3.4, mew=0),
    "rotated": dict(color=BLUE, lw=1.4, ls=(0, (1, 1.2)), marker="s", ms=3.0, mew=0),
}
CHANGE = (0.57, 0.75)
"""The two lattices between which the measured correlation along the diagonal changes its sign."""


def bond_averages(theory):
    """Rows of the bond averages (Fig. 2b of the paper) for one theory, by displacement and sorted by t'/t."""
    rows = [r for r in read("comparison.csv") if (r["panel"], r["theory"]) == ("b", theory)]
    return {d: sorted((r for r in rows if (r["dx"], r["dy"]) == d), key=lambda r: r["tp"]) for d in BONDS}


def sketch(ax, bond, box):
    """Small lattice with the hopping diagonal, and a line that joins the two spins of the bond."""
    inset = ax.inset_axes(box)
    inset.set(xlim=(-0.4, 2.4), ylim=(-0.4, 2.4), aspect="equal")
    inset.axis("off")
    for k in range(3):
        inset.plot([0, 2], [k, k], color="0.75", lw=0.6, zorder=1)
        inset.plot([k, k], [0, 2], color="0.75", lw=0.6, zorder=1)
    for x, y, n in ((0, 0, 2), (1, 0, 1), (0, 1, 1)):
        inset.plot([x, x + n], [y, y + n], color="0.75", lw=0.6, ls=(0, (2, 1.5)), zorder=1)
    inset.plot([0, bond[0]], [0, bond[1]], color=INK, lw=1.4, zorder=2)
    inset.plot([0, bond[0]], [0, bond[1]], "o", color=INK, ms=3.4, mew=0, zorder=3)


def main():
    curves = {t: bond_averages(t) for t in THEORIES}
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.75), width_ratios=(1.35, 1, 1), layout="constrained")
    boxes = ([0.70, 0.68, 0.30, 0.32], [0.62, 0.02, 0.36, 0.32], [0.62, 0.02, 0.36, 0.32])
    for ax, (bond, title), box in zip(axes, BONDS.items(), boxes):
        for theory, rows in curves.items():
            ax.errorbar([r["tp"] for r in rows[bond]], [r["prediction"] for r in rows[bond]], yerr=[r["mc_se"] for r in rows[bond]],
                        elinewidth=0.7, zorder=3, **STYLES[theory])
        rows = curves[THEORIES[0]][bond]
        ax.errorbar([r["tp"] for r in rows], [r["value"] for r in rows], yerr=[r["err_lo"] for r in rows], fmt="o", ms=4, mfc="white", color=INK,
                    elinewidth=0.8, zorder=4)
        ax.axhline(0, color="0.8", lw=0.5, zorder=0)
        ax.axvspan(*CHANGE, color=GRAY, alpha=0.12, lw=0, zorder=0)
        ax.set(xlim=(-0.05, 1.05), xticks=np.arange(5) / 4, xticklabels=("0", "0.25", "0.5", "0.75", "1"), title=title)
        sketch(ax, bond, box)
    axes[0].set_ylabel(r"Spin correlation $C_{\mathbf{d}}$")
    fig.supxlabel("Diagonal hopping $t'/t$, from the square lattice (0) to the triangular lattice (1)", fontsize=8)
    first = axes[0]
    handles = [first.errorbar([], [], yerr=[], fmt="o", ms=4, mfc="white", color=INK, elinewidth=0.8)]
    handles += [first.plot([], [], **STYLES[t])[0] for t in THEORIES]
    fig.legend(handles, ["Experiment", *(LABELS[t] for t in THEORIES)], loc="outside upper left", ncols=3, columnspacing=1.6)
    save(fig, "fig1")


if __name__ == "__main__":
    assert set(PARAMETERS) == {r["tp"] for r in read("comparison.csv")}
    main()
