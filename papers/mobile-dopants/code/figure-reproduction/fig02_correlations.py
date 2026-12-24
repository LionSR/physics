"""Figure 2: the pair across a dopant in the experiment, superpositions on larger lattices, size of the cluster, and local weights."""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.transforms import ScaledTranslation

from common import BLUE, GRAY, GRID, INK, ORANGE, save
from results import CLUSTERS, cluster_near, deviation, exact_near, experiment, local_near, superposition_ratio, window_ratio

T = 0.3333  # temperature of panels c and d in units of t
PAIRS = (((1, 0), (1, 1)), ((1, 0), (0, 1)), ((1, 0), (-1, 0)))  # square bond, diamond bond, across


def pictogram(fig, axis, x, pair, unit=0.075):
    """The dopant (open circle) and the two spins (dots) below the tick at x."""
    place = fig.dpi_scale_trans + ScaledTranslation(x, 0, axis.get_xaxis_transform())
    points = unit * np.array(pair) + [0, -0.17]
    axis.plot(*points.T, "-", color=GRAY, lw=0.7, transform=place, clip_on=False)
    axis.plot(*points.T, "o", color=INK, ms=2.6, transform=place, clip_on=False)
    axis.plot([0], [-0.17], "o", color=INK, mfc="white", mew=0.7, ms=3.6, transform=place, clip_on=False)


def main():
    fig, (a, b, c, d) = plt.subplots(1, 4, figsize=(7.05, 1.7), gridspec_kw=dict(width_ratios=(1.3, 0.95, 0.95, 1.5)))
    fig.subplots_adjust(left=0.08, right=0.997, bottom=0.22, top=0.885, wspace=0.42)

    a.axhline(0, color=GRID, lw=0.8, zorder=0)
    doping, measured, error, signed, signed_error = experiment("3E", "signed")
    mixture = list(experiment("3E", "unsigned"))[3]
    for side in (doping < 0, doping > 0):
        label = side[0]  # one legend entry for the two halves of a line
        a.plot(doping[side], mixture[side], "-^", ms=3.2, color=ORANGE, mfc="white", lw=1, label="positive mixture" if label else None)
        a.errorbar(doping[side], signed[side], signed_error[side], fmt="-s", ms=3, color=BLUE, mfc="white", lw=1, elinewidth=0.8, label="sum with signs" if label else None)
    a.errorbar(doping, measured, error, fmt="o", ms=3.2, color=INK, lw=0.8, label="experiment", zorder=3)
    a.set(xlabel=r"doping $\delta$", ylabel="correlation across dopant", title="(a) experiment", ylim=(-0.098, 0.016))
    handles, labels = a.get_legend_handles_labels()
    order = [labels.index(k) for k in ("experiment", "sum with signs", "positive mixture")]
    a.legend([handles[k] for k in order], [labels[k] for k in order], loc="lower left", bbox_to_anchor=(0.0, -0.03), handlelength=1, handletextpad=0.3,
             labelspacing=0.2, borderaxespad=0.1, fontsize=6)

    b.axhline(1, color=GRID, lw=0.8, zorder=0)
    for data, color, marker in ((window_ratio(0.25), BLUE, "s"), (superposition_ratio(0.25), ORANGE, "^")):
        n = np.array(sorted(data))
        y, e = np.array([data[k] for k in n]).T
        b.errorbar(n, y, e, fmt="-" + marker, ms=3.4, color=color, mfc="white", lw=1, elinewidth=0.8)
    b.text(66, 0.945, "local windows", ha="right", va="top", color=INK, fontsize=6.5)
    b.text(12, 0.6, "superposition", ha="left", va="center", color=INK, fontsize=6.5)
    b.set(xscale="log", xlabel="number of sites", ylabel=r"$C(1)$ / reference", title="(b) no dopant", ylim=(0.5, 1.08))
    b.set_xticks([12, 16, 36, 64], ["12", "16", "36", "64"])
    b.minorticks_off()

    for tprime, color, marker, face in ((0.14, INK, "o", INK), (-0.14, GRAY, "D", "white")):
        y = [100 * deviation(cluster_near, 20, tprime, T, shape) for shape in CLUSTERS]
        c.plot(list(CLUSTERS.values()), y, "-" + marker, ms=3.2, color=color, mfc=face, lw=1, label=rf"$t'{'>' if tprime > 0 else '<'}0$")
    c.set(xlabel="sites of the cluster", ylabel="error (%)", title="(c) room for the hole", ylim=(0, 135), xlim=(0, 14))
    c.set_xticks(list(CLUSTERS.values()))
    c.legend(loc="upper right", handlelength=1.4, labelspacing=0.25)

    d.axhline(0, color=GRID, lw=0.8, zorder=0)
    for start, tprime in ((0, 0.14), (3.5, -0.14)):
        x = start + np.arange(3)
        series = ((exact_near(tprime, T), "o", INK, INK, "exact, 20 sites", -0.12), (local_near(tprime, T, 20), "s", BLUE, "white", "local, 20 sites", 0.06),
                  (local_near(tprime, T, 144), "s", BLUE, BLUE, "local, 144 sites", 0.24), (local_near(tprime, T, 20, "pinned"), "^", ORANGE, "white", "hole at rest", 0.42))
        for (y, e), marker, color, face, label, shift in series:
            d.errorbar(x + shift, y, e, fmt=marker, ms=3.4, color=color, mfc=face, lw=0.8, label=label if start == 0 else None, zorder=3)
        d.text(start + 1.15, -0.168, rf"$t'{'>' if tprime > 0 else '<'}0$", ha="center", va="bottom", fontsize=7, color=INK)
        for k, pair in enumerate(PAIRS):
            pictogram(fig, d, start + k + 0.15, pair)
    d.axvline(2.9, color=GRID, lw=0.8)
    d.set(ylabel="correlation next to hole", title="(d) local weights", ylim=(-0.172, 0.172), xlim=(-0.45, 6.2))
    d.set_xticks([start + k + 0.15 for start in (0, 3.5) for k in range(3)], [""] * 6)
    d.legend(loc="upper left", bbox_to_anchor=(0.0, 1.03), handlelength=0.8, handletextpad=0.3, labelspacing=0.2, borderaxespad=0.1, fontsize=6)

    for axis in (a, b, c, d):
        axis.set_title(axis.get_title(), loc="left")
        axis.set_title("")
    save(fig, "fig2")


if __name__ == "__main__":
    main()
