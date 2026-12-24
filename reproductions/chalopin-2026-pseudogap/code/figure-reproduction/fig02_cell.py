"""Fig. 2: effect of the small lattice. Correlations against distance, the two correlations against each other, and the twelve sites."""
import numpy as np

from common import BLUE, GOLD, INK, RUST, plt, read, save
from compare import at_doping, measured
from fig01_temperature import POINTS, PUBLISHED, STYLES, names, near, published_fit

PERIODS = (2, -2), (3, 3)
"""The lattice of twelve sites repeats after these two displacements."""
STEPS = (1, 0), (0, 1), (-1, 0), (0, -1)
"""The four nearest neighbours of a site."""
SHOWN = 0.287677
"""Temperature of the data set in the left panel, which is marked in the middle panel. Its doping is -0.001."""


def site(x, y):
    """A name for a lattice site that is the same for all sites that differ by periods."""
    (a, b), (c, d) = PERIODS
    size = abs(a * d - b * c)
    return (d * x - c * y) % size, (a * y - b * x) % size


def common_neighbours(x, y, name=site):
    """Number of nearest neighbours that the site (x, y) shares with the origin."""
    return len({name(*s) for s in STEPS} & {name(x + a, y + b) for a, b in STEPS})


def against_distance(ax):
    here = sorted((r for r in read("measurements.csv") if r["T"] == SHOWN), key=lambda r: r["dist"])
    line = [r for r in read("published_fit.csv") if r["T"] == SHOWN]
    ax.plot([r["x"] for r in line], [r["qmc"] for r in line], **PUBLISHED[1])
    ax.errorbar([r["dist"] for r in here], [r["ssFlip"] for r in here], yerr=[r["err_ssFlip"] for r in here], fmt="o", **POINTS)
    T, curves = at_doping(here[0]["delta"])
    ax.plot([1, 2**0.5], curves["ed"][np.argmin(abs(T - SHOWN))] * [-1, 1], "D", ms=4.5, color=BLUE)
    ax.axhline(0, color="0.8", lw=0.5, zorder=0)
    ax.set(xlabel="Distance (sites)", ylabel=r"Staggered correlation, $\pm C(d)$", xlim=(0.6, 6.2), ylim=(-0.01, 0.29), title=f"a  Half filling, $T/t={SHOWN:.2f}$")


def against_each_other(ax):
    fit, (T, curves) = published_fit(), at_doping(0.0)
    sets, marked = {}, np.argmin(abs(T - SHOWN))
    for r in near(measured(), 0.0):
        sets.setdefault(r["T"], {})[r["d2"]] = r
    ax.plot([-fit[t, 1][0] for t in sets], [fit[t, 2][0] for t in sets], **PUBLISHED[1])
    for theory, style in STYLES.items():
        nearest, diagonal = curves[theory].T
        ax.plot(-nearest, diagonal, **style)
        ax.plot(-nearest[marked], diagonal[marked], "D", ms=4.5, color=style["color"], zorder=5)
    for t, s in sets.items():
        style = POINTS | (dict(mfc=INK) if t == SHOWN else {})
        ax.errorbar(-s[1]["value"], s[2]["value"], xerr=s[1]["err_ssFlip"], yerr=s[2]["err_ssFlip"], fmt="o", zorder=4, **style)
    ax.set(xlabel="Nearest neighbours, $-C(1)$", ylabel=r"Diagonal neighbours, $C(\sqrt{2})$", xlim=(0.05, 0.55), ylim=(0, 0.5), title="b  Half filling, all temperatures")


def lattice(ax):
    marks = {site(0, 0): ("A", INK), site(1, -1): ("B", RUST), **{site(*s): (str(k), GOLD) for k, s in enumerate(STEPS, 1)}}
    for x in range(-2, 4):
        for y in range(-3, 3):
            ax.plot([x, x + 1], [y, y], [x, x], [y, y + 1], color="0.85", lw=0.7, zorder=0)
            name, color = marks.get(site(x, y), ("", "0.75"))
            ax.plot(x, y, "o", ms=11 if name else 4, color=color, mew=0)
            ax.text(x, y - 0.03, name, ha="center", va="center", color="white", fontsize=7.5)
    ax.set(xlim=(-2.5, 3.5), ylim=(-3.5, 2.5), aspect="equal", anchor="N", title="c  Twelve sites, repeated")
    ax.axis("off")


def main():
    fig, (left, middle, right) = plt.subplots(1, 3, figsize=(7.2, 3.1), layout="constrained", width_ratios=(1, 1, 0.95))
    against_distance(left)
    against_each_other(middle)
    lattice(right)
    handles, labels = names()
    labels[0] = "Experiment"
    fig.legend([handles[0], *handles[2:]], [labels[0], *labels[2:]], loc="outside upper left", ncols=3, columnspacing=2)
    save(fig, "fig2")
    print("common nearest neighbours along the two diagonals:", common_neighbours(1, 1), "and", common_neighbours(1, -1),
          "on twelve sites,", common_neighbours(1, 1, lambda *r: r), "on a large lattice")


if __name__ == "__main__":
    main()
