"""Figure 2: the exact line at U = 0 against the published curves with their 68% bands.

Reads data/exact_lines.csv, data/published_lines.csv, data/random_lines.csv and data/measured_lines.csv.
"""

from common import BLUE, GRAY, INK, RUST, label, panel, plt, save
from hdlines import tables
from hdlines.lattice import ALL_TIMES


def curve(table, column="value", *, size, flux, distance, series):
    """One line at a fixed distance and U = 0, as a function of time."""
    found = tables.lines(table, column, size=size, flux=flux, U=0, series=series)
    return [found[size, flux, 0, t][distance - 3] for t in ALL_TIMES]


def draw(axis, size, flux, distance, with_models):
    choice = dict(size=size, flux=flux, distance=distance)
    axis.fill_between(
        ALL_TIMES,
        curve("published_lines.csv", "lower", **choice, series="mitigated"),
        curve("published_lines.csv", "upper", **choice, series="mitigated"),
        color=RUST,
        alpha=0.2,
        lw=0,
    )
    axis.plot(ALL_TIMES, curve("exact_lines.csv", **choice, series="circuit"), color=INK, lw=1.9)
    if with_models:
        axis.plot(ALL_TIMES, curve("published_lines.csv", **choice, series="tensor_network"), color=BLUE, lw=1.3)
        axis.plot(ALL_TIMES, curve("random_lines.csv", **choice, series="paper"), color=GRAY, lw=1.1, ls=(0, (3, 1.6)))
    axis.plot(ALL_TIMES, curve("published_lines.csv", **choice, series="mitigated"), "o", color=RUST, ms=3.4)
    axis.plot(
        ALL_TIMES, curve("measured_lines.csv", **choice, series="all"), "o", color=RUST, mfc="white", ms=3.8, mew=0.9
    )
    axis.set(xlim=(0.2, 1.24), xlabel="time t", ylabel=rf"$|V_{{hd}}|$ at distance {distance}")


def main():
    figure, axes = plt.subplots(1, 3, figsize=(7.05, 2.45))
    draw(axes[0], 6, "0", 8, True)
    axes[0].set(ylim=(0, 0.15), title=panel("a", "6×6, no flux"))
    label(axes[0], 1.22, 0.0725, "tensor network", ha="right")
    label(axes[0], 0.62, 0.0385, "exact", ha="left")
    label(axes[0], 1.22, 0.004, "published (points)", ha="right")
    label(axes[0], 0.42, 0.118, "dashed: random\nbitstrings", ha="left")
    draw(axes[1], 6, "pi", 8, True)
    axes[1].set(ylim=(0, 0.15), title=panel("b", "6×6, flux π"))
    label(axes[1], 1.23, 0.121, "tensor\nnetwork", ha="right")
    label(axes[1], 0.64, 0.128, "exact\ncircuit", ha="right")
    label(axes[1], 0.62, 0.048, "published", ha="left")
    draw(axes[2], 5, "0", 6, False)
    axes[2].set(ylim=(0, 0.075), title=panel("c", "5×5, no flux, same samples"))
    label(axes[2], 1.23, 0.054, "opposite-spin\nneighbours added", ha="right")
    label(axes[2], 0.55, 0.011, "as published")
    save(figure, "fig2")


if __name__ == "__main__":
    main()
