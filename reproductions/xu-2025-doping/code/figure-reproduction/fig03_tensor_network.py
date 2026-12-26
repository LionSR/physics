"""Fig. 3: what the tensor network still depends on. Three arrangements of the holes, and the excess at √2 against the energy."""
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from common import BLUE, GOLD, GRAY, INK, PLUM, plt, read, save
from compare import LARGE, STARTS, average, excess, measured, network, network_points
from fig01_doping import SHAPES

SPINS = LinearSegmentedColormap.from_list("spins", (PLUM, "white", GOLD))
LIMIT = 0.6   # end of the color scale
LOWEST, LOWEST_ERR = -0.70449, 0.00129   # published estimate of the ground-state energy per site for 8 x 8 sites and 56 atoms, arXiv:2502.13454


def pattern(state):
    """Doping and spin of every site, the spin with the sign that makes an alternating pattern uniform."""
    rows = sorted((r["y"], r["x"], r["doping"], (-1) ** (r["x"] + r["y"]) * r["spin"]) for r in read("pattern.csv") if r["state"] == state)
    size = round(len(rows) ** 0.5)
    return np.array([r[2:] for r in rows]).T.reshape(2, size, size)


def maps(fig, axes):
    for ax, start, letter in zip(axes, STARTS, "abc", strict=True):
        state, = network(start=start, n_up=112, **LARGE)
        doping, spin = pattern(state["state"])
        y, x = np.indices(doping.shape) + 1
        image = ax.pcolormesh(x, y, spin, cmap=SPINS, vmin=-LIMIT, vmax=LIMIT, rasterized=True)
        ax.scatter(x, y, s=50 * np.maximum(doping, 0), color=INK, lw=0)
        ax.set(aspect="equal", xticks=(1, 8, 16), yticks=(1, 8, 16) if ax is axes[0] else (), xlabel="Column")
        ax.set_title(f"{letter}  {start.capitalize()}")
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0)
    axes[0].set_ylabel("Row")
    fig.colorbar(image, ax=list(axes), location="bottom", shrink=0.45, aspect=25, ticks=(-0.5, 0, 0.5), label="Alternating spin")


def energies(ax):
    value, error = average(*excess(measured(3, 2), 0, 2))
    ax.axhspan(value - error, value + error, color="0.9", lw=0)
    ax.axvspan(LOWEST - LOWEST_ERR, LOWEST + LOWEST_ERR, color="0.9", lw=0)
    ax.axhline(0, color="0.5", lw=0.6)
    for start, shape in SHAPES.items():
        states = network(start=start, lattice="8x8")
        points = {s["state"]: (s["energy_per_site"], *(x[0] for x in excess(network_points([s], 2), 0, 2))) for s in states}
        for s in states:
            x, y, error = points[s["state"]]
            ax.errorbar(x, y, yerr=error, color=BLUE, elinewidth=0.7, ms=3.6, mew=0.8, zorder=4, **shape)
            if s["preparation"] == "optimized":   # from the state with the same D after the evolution
                first, = (points[q["state"]] for q in states if q["D"] == s["D"] and q["preparation"] == "simple_update")
                ax.annotate("", (x, y), first[:2], arrowprops=dict(arrowstyle="->", color=GRAY, lw=0.8, shrinkA=3, shrinkB=3))
    ax.text(-0.6745, value, "Experiment", va="center", fontsize=6.5)
    ax.text(LOWEST + 0.0022, 0.0565, "Lowest energy\n(estimate)", ha="right", va="top", fontsize=6.5)
    ax.set(xlim=(-0.673, -0.7075), ylim=(-0.012, 0.058), xticks=(-0.68, -0.69, -0.7), xlabel="Energy per site ($t$)", ylabel="Excess at the distance √2")
    ax.set_title("d  8 × 8 sites")


def settle(fig):
    """Round the positions that the layout gives to the axes. Their last digits depend on the order in which Python stores a set."""
    fig.draw_without_rendering()
    fig.set_layout_engine("none")
    for ax in fig.axes:
        ax.set_position(np.round(ax.get_position(original=True).bounds, 6))


def main():
    fig = plt.figure(figsize=(7.2, 2.6), layout="constrained")
    left, right = fig.subfigures(1, 2, width_ratios=(2.55, 1))
    maps(left, left.subplots(1, 3))
    energies(right.subplots())
    settle(fig)
    save(fig, "fig3")


if __name__ == "__main__":
    main()
