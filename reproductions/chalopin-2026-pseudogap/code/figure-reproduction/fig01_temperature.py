"""Fig. 1: spin correlations of nearest and diagonal neighbours against temperature at three dopings, measured and in four theories."""
import numpy as np

from common import BLUE, GOLD, GRAY, INK, RUST, TEAL, plt, read, save
from compare import THEORIES, at_doping, measured

STYLES = {
    "ed": dict(color=BLUE, lw=1.7),
    "exchange": dict(color=TEAL, lw=1.3, ls=(0, (5, 1.6))),
    "real20": dict(color=GOLD, lw=1.3, ls=(0, (5, 1.4, 1, 1.4))),
    "tdvp": dict(color=RUST, lw=1.3, ls=(0, (1, 1.2))),
}
PUBLISHED = "Published Monte Carlo, fitted to the data", dict(color=GRAY, lw=3.4, alpha=0.45, solid_capstyle="round")
POINTS = dict(ms=3.6, mfc="white", color=INK, elinewidth=0.7)
SYMBOLS = {-1: ("o", "Experiment, holes or half filling"), 1: ("s", "Experiment, doublons")}
DOPINGS = {0.0: 0.006, 0.1: 0.01, 0.2: 0.01}
"""Doping of the three columns, and the largest distance of a data set from it."""


def published_fit():
    """The Monte Carlo result that the authors fitted to every data set, at both distances of the comparison, with its error.

    The release has it at steps of 0.1 in the distance. It consists of straight lines between the distances of the lattice,
    so the line through its values at 1.3 and 1.4 is continued to sqrt(2). The keys are temperature and squared distance.
    """
    line = {(r["T"], round(10 * r["x"])): (r["qmc"], r["err_qmc"]) for r in read("published_fit.csv")}
    out = {}
    for T, step in line:
        if step == 10:
            (a, _), (b, error) = line[T, 13], line[T, 14]
            out[T, 1] = -line[T, 10][0], line[T, 10][1]
            out[T, 2] = b + (2**0.5 - 1.4) * (b - a) / 0.1, error
    return out


def near(rows, doping):
    """The measurements that belong to one column, by temperature."""
    return sorted((r for r in rows if abs(abs(r["delta"]) - doping) < DOPINGS[doping]), key=lambda r: r["T"])


def names():
    """Handles and labels of the legend: the experiment, the published fit and the four theories."""
    ax = plt.figure().add_subplot()
    points = [ax.errorbar([], [], yerr=[], fmt=marker, **POINTS) for marker, _ in SYMBOLS.values()]
    lines = [ax.plot([], [], **style)[0] for style in (PUBLISHED[1], *STYLES.values())]
    plt.close(ax.figure)
    return points + lines, [*(name for _, name in SYMBOLS.values()), PUBLISHED[0], *(THEORIES[k] for k in STYLES)]


def main():
    rows, fit = measured(), published_fit()
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 4.7), sharex=True, sharey="row", layout="constrained")
    for column, doping in zip(axes.T, DOPINGS):
        T, curves = at_doping(doping)
        for ax, d2 in zip(column, (1, 2)):
            here = [r for r in near(rows, doping) if r["d2"] == d2]
            ax.plot([r["T"] for r in here], [fit[r["T"], d2][0] for r in here], zorder=1, **PUBLISHED[1])
            for theory, style in STYLES.items():
                ax.plot(T, curves[theory][:, d2 - 1], zorder=2, **style)
            for sign, (marker, _) in SYMBOLS.items():
                points = [r for r in here if (r["delta"] > DOPINGS[0.0]) == (sign > 0)]
                if points:
                    x, y, dx, dy = np.transpose([[r[k] for k in ("T", "value", "err_T", "err_ssFlip")] for r in points])
                    ax.errorbar(x, y, yerr=dy, xerr=dx, fmt=marker, zorder=4, **POINTS)
            ax.axhline(0, color="0.8", lw=0.5, zorder=0)
        column[0].set_title(f"Doping {100 * doping:.0f}%" if doping else "Half filling")
        column[1].set_xlabel("Temperature $T/t$")
    axes[0, 0].set(ylabel="Nearest neighbours, $C(1)$", xlim=(0.18, 0.98), ylim=(-0.62, 0.03))
    axes[1, 0].set(ylabel=r"Diagonal neighbours, $C(\sqrt{2})$", ylim=(-0.03, 0.58))
    fig.legend(*names(), loc="outside upper left", ncols=3, columnspacing=2)
    save(fig, "fig1")


if __name__ == "__main__":
    main()
