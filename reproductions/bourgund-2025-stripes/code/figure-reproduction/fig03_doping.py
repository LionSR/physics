"""Fig. 3: hole correlations between chains against the doping."""
import numpy as np

from common import GRAY, INK, plt, save
from compare import AGAINST_DOPING, CLOUD, SIMULATED, column, measured, predictions, simulation
from fig02_distance import MODELS, PUBLISHED, legend

TITLES = "Neighbouring chains", "On the diagonal", "Two chains apart", "Three chains apart"
GRID = np.arange(12, 28.5, 0.5) / CLOUD


def bands(ax, name, model, color, **line):
    """The calculation at T/t_x = 0.40 as a line, and the area between it and the one at 0.33."""
    warm, cold = (predictions(GRID, name, model, beta)[0] for beta in (2.5, 3.0))
    ax.fill_between(100 * GRID, warm, cold, color=color, alpha=0.22, lw=0)
    ax.plot(100 * GRID, warm, color=color, lw=1.3, **line)


def points(ax, d, **style):
    doping, value, error = measured("2c", d)
    ax.errorbar(100 * doping, value, yerr=error, fmt="o", mfc="white", elinewidth=0.8, ms=3.8, zorder=4, **{"color": INK, "label": "Experiment", **style})


def main():
    fig, axes = plt.subplots(1, 4, figsize=(7.2, 3.2), layout="constrained", sharey=True)
    for ax, d, letter, title in zip(axes, AGAINST_DOPING, "abcd", TITLES, strict=True):
        ax.axhline(0, color=GRAY, lw=0.6)
        for model, (color, label) in MODELS.items():
            bands(ax, column(d), model, color, label=label)
        points(ax, d)
        if d in SIMULATED:
            doping, _, _, value = simulation(d)
            ax.plot(100 * doping, value, **PUBLISHED)
        ax.set(xlim=(10.5, 26.5), xticks=(12, 16, 20, 24))
        ax.set_title(f"{letter}  {title}")
    axes[0].set_ylabel("Hole correlation $g(d)-1$, offset subtracted")
    fig.supxlabel("Doping (%)", fontsize=8)
    legend(fig, axes[0])
    save(fig, "fig3")


if __name__ == "__main__":
    main()
