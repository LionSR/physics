"""Fig. 2: hole correlations at a doping of 18% against the distance across and along the chains, and for chains far apart against the displacement along them."""
import numpy as np

from common import BLUE, GOLD, GRAY, INK, RUST, plt, save
from compare import CUTS, DISPLACED, DOPING, at, column, far_chains, measured, simulation

MODELS = {"exchange": (BLUE, "Exchange only"), "hopping": (RUST, "Exchange and hopping over two chains")}
PUBLISHED = dict(marker="^", ls="none", color=GOLD, ms=5.5, mew=0, zorder=5, label="Published simulation, evaluated like the experiment")


def panels():
    """Title and label, and for every x the column of the calculated tables and the measured value with its error."""
    for title, axis in (("a  Across the chains", 1), ("b  Along the chains", 0)):
        cut = [d for d in CUTS if d[1 - axis] == 0]
        yield title, "Distance (sites)", [d[axis] for d in cut], [column(d) for d in cut], [measured("2b", d)[1:, 0] for d in cut]
    yield "c  Two to six chains apart", "Displacement (sites)", DISPLACED, [f"far {dx}" for dx in DISPLACED], [far_chains((dx,)) for dx in DISPLACED]


def legend(fig, ax):
    """One legend above all panels, in the same order in Figs. 2 and 3."""
    entries = dict(zip(*reversed(ax.get_legend_handles_labels()), strict=True))
    order = *(label for _, label in MODELS.values()), "Experiment", PUBLISHED["label"]
    fig.legend([entries[k] for k in order], order, loc="outside upper left", ncols=2, columnspacing=1.8)


def main():
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 3.1), layout="constrained")
    for ax, (title, xlabel, x, names, points) in zip(axes, panels(), strict=True):
        ax.axhline(0, color=GRAY, lw=0.6)
        for model, (color, label) in MODELS.items():
            warm, cold = (np.array([at(DOPING, name, model, beta)[0] for name in names]) for beta in (2.5, 3.0))
            ax.fill_between(x, warm, cold, color=color, alpha=0.22, lw=0)
            ax.plot(x, warm, color=color, lw=1.3, label=label)
        value, error = np.array(points).T
        ax.errorbar(x, value, yerr=error, fmt="o", mfc="white", color=INK, elinewidth=0.8, ms=4.2, zorder=4, label="Experiment")
        ax.set(xlabel=xlabel, xticks=x)
        ax.set_title(title)
    axes[0].plot((1, 2), [simulation(d)[3] for d in ((0, 1), (0, 2))], **PUBLISHED)
    axes[0].set_ylabel("Hole correlation $g(d)-1$, offset subtracted")
    legend(fig, axes[0])
    save(fig, "fig2")


if __name__ == "__main__":
    main()
