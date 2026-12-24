"""Fig. 1: what a virtual hop does to the image, the correlation against distance in the experiment and three theories, and the differences."""
import numpy as np

from common import BLUE, INK, RUST, TEAL, plt, save
from compare import THEORIES, measured, predictions

LINES = {"heisenberg": dict(color=RUST, ls=(0, (4, 1.6)), lw=1.3), "dressed": dict(color=BLUE, ls="-", lw=1.5),
         "hubbard": dict(color=TEAL, ls="-", lw=0.7, marker="D", ms=2.4, mfc=TEAL, mew=0)}


def spin(ax, x, y, up, color=INK):
    tip = 0.27 if up else -0.27
    ax.annotate("", (x, y + tip), (x, y - tip), arrowprops=dict(arrowstyle="-|>,head_width=0.16,head_length=0.3", color=color, lw=1.3, shrinkA=0, shrinkB=0))


def sketch(ax):
    """Four sites of a row before a virtual hop, during it and in the image."""
    ax.set(xlim=(-0.6, 3.6), ylim=(-0.6, 5.9), aspect="equal", anchor="N")
    ax.axis("off")
    for y in (4.6, 2.3, 0):
        for x in range(4):
            ax.plot([x - 0.34, x + 0.34], [y - 0.42, y - 0.42], color="0.55", lw=1.4, solid_capstyle="butt")
    for x, up in enumerate((True, False, True, False)):
        spin(ax, x, 4.6, up)
        if x in (0, 3):
            spin(ax, x, 2.3, up)
            spin(ax, x, 0, up)
    spin(ax, 1.87, 2.3, True)
    spin(ax, 2.13, 2.3, False)
    ax.annotate("", (1.9, 2.95), (1.0, 2.95), arrowprops=dict(arrowstyle="-|>,head_width=0.12,head_length=0.24", color=RUST, lw=0.9, connectionstyle="arc3,rad=-0.35"))
    for x in (1, 2):
        ax.plot(x, 0, "o", ms=8, mfc="none", mec=RUST, mew=0.8, ls="none")
    for y, text in ((5.25, "spins of the magnet"), (3.3, "a virtual hop"), (0.65, "image: two empty sites")):
        ax.text(1.5, y, text, ha="center", va="bottom")


def main():
    d2, value, error = measured()
    d, theories = np.sqrt(d2), predictions(d2)
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.2, 3.3), layout="constrained", gridspec_kw=dict(width_ratios=(0.62, 1.15, 1.15)))
    sketch(a)
    a.set_title("a")
    b.errorbar(d, value, yerr=error, fmt="o", mfc="white", color=INK, elinewidth=0.7, ms=3.4, zorder=4, label="Experiment")
    c.fill_between(d, -error, error, color="0.9", lw=0)
    c.axhline(0, color="0.5", lw=0.6)
    for theory, name in THEORIES.items():
        known = np.isfinite(theories[theory])
        b.plot(d[known], theories[theory][known], label=name, zorder=3, **LINES[theory])
        c.plot(d[known], (theories[theory] - value)[known], zorder=3, **LINES[theory])
    b.set(xlabel="Distance (sites)", ylabel="Spin correlation, alternating sign", xlim=(0.6, 9.3), ylim=(0, 0.47))
    c.set(xlabel="Distance (sites)", ylabel="Theory minus experiment", xlim=(0.6, 9.3), ylim=(-0.052, 0.098))
    b.set_title("b")
    c.set_title("c")
    c.text(4.95, -0.0455, "grey: error bar of the experiment", ha="center", va="center", color="0.35")
    handles, names = b.get_legend_handles_labels()
    order = names.index("Experiment"), *(names.index(name) for name in THEORIES.values())
    fig.legend([handles[k] for k in order], [names[k] for k in order], loc="outside upper left", ncols=2, columnspacing=2.5)
    save(fig, "fig1")


if __name__ == "__main__":
    main()
