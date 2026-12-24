"""Fig. 2: maps of the spin correlations around one atom on four lattices, measured and in both theories."""
import numpy as np

from common import GRAY, INK, plt, save
from compare import HEXAGON, MAPS, THEORIES, calculated, measured_map, orbit, visible
from fig01_bonds import STYLES

ROWS = {"experiment": "Experiment", "longitudinal": "Mixture, fixed spin axis", "rotated": "Mixture, averaged over axes"}
AREA = 420
"""Area of the symbol for a correlation of one, in square points."""


def lattice_vectors(tp):
    """The angle between the axes grows from 90 to 120 degrees with t'/t, so that equal hoppings are drawn with equal lengths."""
    angle = np.deg2rad(90 + 30 * tp)
    return np.array([[1, 0], [np.cos(angle), np.sin(angle)]])


def correlations(row, tp):
    """Correlations of one map by displacement, without the central site."""
    sites = [d for d in HEXAGON if d != (0, 0)]
    if row == "experiment":
        measured = measured_map(tp)
        return {d: measured[d][0] for d in sites}
    cells = calculated()
    return {d: cells[row, tp, *orbit(*d)]["prediction"] for d in sites}


def draw(ax, values, vectors, color):
    """Lattice with a circle on every site, whose area gives the strength of the correlation."""
    sites = [*values, (0, 0)]
    for step, line in (((1, 0), "-"), ((0, 1), "-"), ((1, 1), ":")):
        for d in sites:
            if visible(*np.add(d, step)):
                ax.plot(*(np.array([d, np.add(d, step)]) @ vectors).T, line, color="0.86", lw=0.6, zorder=1)
    c = np.array(list(values.values()))
    ax.scatter(*(np.array(list(values)) @ vectors).T, s=AREA * abs(c), c=[color if v > 0 else "white" for v in c], edgecolors=color,
               linewidths=0.9, zorder=3)
    ax.plot(0, 0, "x", color=GRAY, ms=4, mew=0.8, zorder=3)


def main():
    fig, axes = plt.subplots(len(ROWS), len(MAPS), figsize=(7.2, 5.9), layout="constrained")
    for line, (row, label) in zip(axes, ROWS.items()):
        color = STYLES[row]["color"] if row in THEORIES else INK
        for ax, tp in zip(line, MAPS):
            draw(ax, correlations(row, tp), lattice_vectors(tp), color)
            ax.set(aspect="equal", xlim=(-3.6, 3.6), ylim=(-3.4, 3.4))
            ax.axis("off")
        line[0].text(-0.02, 0.5, label, transform=line[0].transAxes, rotation=90, ha="right", va="center", color=color, fontsize=8)
    for ax, tp in zip(axes[0], MAPS):
        ax.set_title(f"$t'/t$ = {tp:.2f}", loc="center")
    key = [(0.1, INK, "parallel"), (0.1, "white", "antiparallel"), *((v, "white", f"$|C_{{\\mathbf{{d}}}}|$ = {v:g}") for v in (0.01, 0.03, 0.1, 0.3))]
    handles = [ax.scatter([], [], s=AREA * v, c=fill, edgecolors=INK, linewidths=0.9) for v, fill, _ in key]
    fig.legend(handles, [label for *_, label in key], loc="outside lower center", ncols=len(key), columnspacing=2, handletextpad=0.6)
    save(fig, "fig2")


if __name__ == "__main__":
    main()
