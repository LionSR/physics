"""Fig. 1: nine spin correlations, measured and in three theories, with a sketch of the bond in every panel."""
import numpy as np

from common import COLORS, INK, plt, read, save
from compare import PANELS, SIDES

LABELS = {
    "2A": r"$C^{(2)}(1)$", "2B": r"$C^{(2)}(\sqrt{2})$", "2C": r"$C^{(2)}(2)$", "3C": r"$C^{(3)}$", "3D": r"$C^{(3)}$", "3E": r"$\tilde C^{(3)}$",
    "3F": r"$E_{\mathcal{S}}/E_{\mathcal{A}}$", "4C": r"$C^{(4)}$", "4D": r"$C^{(4)}$",
}
SKETCHES = {  # dopants, spins, and the corner of the panel that is free
    "2A": ([], [(0, 0), (1, 0)], "lower right"), "2B": ([], [(0, 0), (1, 1)], "upper right"), "2C": ([], [(-1, 0), (1, 0)], "upper right"),
    "3C": ([(0, 0)], [(1, 1), (1, 0)], "upper left"), "3D": ([(0, 0)], [(1, 0), (0, 1)], "lower right"), "3E": ([(0, 0)], [(-1, 0), (1, 0)], "lower left"),
    "3F": ([(0, 0)], [(0, 1), (1, 0), (0, -1), (-1, 0)], "upper left"), "4C": ([(0, 0), (1, 0)], [(0, 1), (1, 1)], "upper left"),
    "4D": ([(0, 0), (1, 1)], [(1, 0), (0, 1)], "lower right"),
}
THEORIES = {
    "signed": ("Thermal equilibrium (Monte Carlo)", dict(lw=1.7)),
    "unsigned": ("Mixture of Gaussian states", dict(lw=1.2, ls=(0, (1, 1.2)))),
    "cylinder": ("Tensor network (published)", dict(lw=0.8, ls=(0, (5, 2)))),
}


def sketch(ax, dopants, spins, corner):
    """Small lattice with open circles for the dopants and joined dots for the spins that are compared."""
    vertical, horizontal = corner.split()
    box = ax.inset_axes([0.0 if horizontal == "left" else 0.78, 0.0 if vertical == "lower" else 0.72, 0.22, 0.28])
    box.set(xlim=(-1.6, 1.6), ylim=(-1.6, 1.6), aspect="equal")
    box.axis("off")
    box.patch.set_alpha(0)
    grid = np.array([(x, y) for x in (-1, 0, 1) for y in (-1, 0, 1)])
    box.plot(*grid.T, ".", ms=1.6, color="0.7", zorder=1)
    if len(spins) == 2:
        box.plot(*np.transpose(spins), color=INK, lw=1.0, zorder=2)
        box.plot(*np.transpose(spins), "o", ms=2.8, color=INK, mew=0, zorder=3)
    else:  # the split pattern, with equal spins on two neighbouring arms of the star
        for k, spin in enumerate(spins):
            x, y = spin
            tip = 0.55 if k < 2 else -0.55
            box.annotate("", (x, y + tip), (x, y - tip),
                         arrowprops=dict(arrowstyle="-|>,head_width=0.12,head_length=0.2", color=INK, lw=0.9, shrinkA=0, shrinkB=0))
    if dopants:
        box.plot(*np.transpose(dopants), "o", ms=4.2, mfc="white", mec=INK, mew=0.9, zorder=4)


def main():
    rows, network = read("comparison.csv"), read("tensor_network.csv")
    fig, axes = plt.subplots(3, 3, figsize=(7.2, 6.0), sharex=True, layout="constrained")
    for ax, (panel, (title, *_)) in zip(axes.flat, PANELS.items()):
        for side, sign in SIDES.items():
            here = sorted((r for r in rows if r["observable"].startswith(panel) and r["doping"] * sign > 0), key=lambda r: r["doping"])
            curves = {t: [r for r in here if r["theory"] == t] for t in ("signed", "unsigned")}
            for theory, (_, line) in THEORIES.items():
                points = curves.get(theory, curves["signed"])
                x, y = np.transpose([(r["doping"], r["cylinder" if theory == "cylinder" else "prediction"]) for r in points])
                ax.plot(x, y, color=COLORS[side], **line)
            band = [(r["doping"], r["value"]) for r in network if (r["panel"], r["curve"]) == (panel, f"band {side}s")]
            ax.fill(*np.transpose(band), color=COLORS[side], alpha=0.14, lw=0, zorder=0)
            x, y, error = np.transpose([(r["doping"], r["value"], r["err_lo"]) for r in curves["signed"]])
            ax.errorbar(x, y, yerr=error, fmt="o", mfc="white", color=COLORS[side], elinewidth=0.7, zorder=4)
        ax.axhline(1 if panel == "3F" else 0, color="0.8", lw=0.5, zorder=0)
        ax.set(ylabel=LABELS[panel], xlim=(-0.32, 0.33), xticks=[-0.2, 0, 0.2])
        ax.set_title(f"{panel}  {title}")
        sketch(ax, *SKETCHES[panel])
    first = axes[0, 0]
    first.set_title("2A  Nearest neighbours (sets T)")
    for x, y, side in ((0.12, 0.3, "hole"), (0.7, 0.42, "doublon")):
        first.text(x, y, f"{side}s", transform=first.transAxes, color=COLORS[side])
    for ax in axes[2]:
        ax.set_xlabel(r"Doping $\delta$")
    handles = [first.errorbar([], [], yerr=[], fmt="o", mfc="white", color=INK, elinewidth=0.7)]
    handles += [first.plot([], [], color=INK, **line)[0] for _, line in THEORIES.values()]
    fig.legend(handles, ["Experiment", *(name for name, _ in THEORIES.values())], loc="outside upper left", ncols=4, columnspacing=1.6)
    save(fig, "fig1")


if __name__ == "__main__":
    main()
