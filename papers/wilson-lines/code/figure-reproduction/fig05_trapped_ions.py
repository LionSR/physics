"""Figure 5: the trapped-ion experiment and exact clusters at U = 4.

Reads data/trapped_ion_lines.csv, trapped_ion_shuffled.csv, trapped_ion_loops.csv, cluster_lines.csv and
cluster_random.csv. All values are averages over 1 <= t <= 2.
"""

import numpy as np

from common import BLUE, GRAY, INK, RUST, label, panel, plt, save
from hdlines import tables
from results import LARGER, cluster_line, ion_line

U = 4
DISTANCES = (3, 4, 5)
RAW = dict(color=RUST, marker="o", ms=3.8, lw=0, elinewidth=0.9)
MITIGATED = dict(color=RUST, marker="^", ms=4, lw=0, mfc="white")
SHUFFLED = dict(color=GRAY, lw=1.4)
NETWORK = dict(color=BLUE, lw=1.2, marker="D", ms=3)
DASHED = (0, (3, 1.6))


def measured(name, **choice):
    """Rows of the released shots before and after shuffling, for all shots and 1 <= t <= 2."""
    return tables.read(name, U=U, source="device", selection="all", first_time=1, **choice)


def draw_lines(axis):
    values, errors = zip(*[ion_line(U, "device", M) for M in DISTANCES], strict=True)
    axis.plot(DISTANCES, [-ion_line(U, "tensor_network", M)[0] for M in DISTANCES], **NETWORK)
    axis.plot(DISTANCES, [-r["shuffled"] for r in measured("trapped_ion_shuffled.csv")], **SHUFFLED)
    axis.errorbar(DISTANCES, np.negative(values), errors, **RAW)
    axis.set(xlim=(2.75, 5.3), ylim=(0, 0.031), xticks=DISTANCES, xlabel="distance M", ylabel=r"$|V_{hd}|$")
    axis.set_title(panel("a", "Line"))
    label(axis, 3.75, 0.0277, "tensor network")
    label(axis, 2.86, 0.0108, "ions")
    label(axis, 3.95, 0.0072, "sites shuffled")


def draw_loops(axis, name, title, **shape):
    rows = sorted(measured("trapped_ion_loops.csv", **shape), key=lambda r: r[name])
    x = [r[name] for r in rows]
    axis.plot(x, [r["shuffled"] for r in rows], **SHUFFLED)
    axis.plot(x, [r["shuffled_mitigated"] for r in rows], ls=DASHED, **SHUFFLED)
    axis.errorbar(x, [r["published"] for r in rows], [r["difference_error"] for r in rows], **RAW)
    axis.plot(x, [r["mitigated"] for r in rows], **MITIGATED)
    axis.set(yscale="log", xlabel=name, title=title, xticks=x[:: 1 + len(x) // 8])


def draw_clusters(axis):
    M = np.array((3, 4))
    for shape in LARGER:
        exact, random = (
            np.array([-cluster_line(U, shape, m, constraints=c)[0] for m in M]) for c in (None, "all_neighbours")
        )
        axis.plot(M, exact, color=INK, marker="D", mfc="white", ms=3.8, lw=1.2)
        axis.plot(M, random, color=GRAY, marker="s", ms=3.4, lw=1, ls=DASHED)
        axis.plot(M, exact - random, color=RUST, marker="o", ms=3.4, lw=1)
    axis.set(xlim=(2.75, 4.25), ylim=(0, 0.0125), xticks=M, yticks=(0, 0.005, 0.01), xlabel="distance M")
    axis.set(ylabel=r"$|V_{hd}|$", title=panel("d", "20 sites"))
    label(axis, 3.0, 0.0101, "exact")
    label(axis, 3.42, 0.0057, "random")
    label(axis, 3.12, 0.0024, "exact − random")


def main():
    figure, axes = plt.subplots(1, 4, figsize=(7.05, 2.35))
    draw_lines(axes[0])
    draw_loops(axes[1], "perimeter", panel("b", "Loops, area 10"), area=10)
    draw_loops(axes[2], "area", panel("c", "Perimeter 16"), perimeter=16)
    axes[1].set(ylabel="$W$", ylim=(0.0014, 0.13))
    axes[2].set(ylabel="$W$", ylim=(0.0125, 0.085), yticks=(0.02, 0.04, 0.08))
    axes[2].yaxis.set_major_formatter("{x:g}")
    axes[2].yaxis.set_minor_formatter("")
    label(axes[1], 17.6, 0.05, "mitigated")
    label(axes[1], 14.0, 0.0105, "raw")
    label(axes[2], 9.6, 0.069, "mitigated")
    label(axes[2], 10.2, 0.0153, "raw")
    draw_clusters(axes[3])
    save(figure, "fig5")


if __name__ == "__main__":
    main()
