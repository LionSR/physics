"""Figure 1: the line counts bonds, and random bitstrings reproduce the published line.

Reads data/bond_count.csv, data/published_lines.csv and data/random_lines.csv.
"""

import numpy as np

from common import GRAY, INK, RUST, label, panel, plt, save
from hdlines import tables
from hdlines.lattice import EARLY, LATE

PATH = [(0, 0), (1, 0), (1, 1), (2, 1), (3, 1), (3, 2)]


def draw_path(axis):
    """Panel a: one path at distance 5 on a cut-out of the lattice."""
    axis.set_aspect("equal")
    axis.axis("off")
    axis.set_title(panel("a", "A line at distance 5"))
    sites = [(x, y) for x in range(5) for y in range(4)]
    for x, y in sites:
        for dx, dy in ((1, 0), (0, 1)):
            if (x + dx, y + dy) in sites:
                axis.plot([x, x + dx], [y, y + dy], color=GRAY, lw=0.5, alpha=0.6, zorder=0)
    for k in range(5):
        counts = 0 < k < 4
        axis.plot(
            *zip(PATH[k], PATH[k + 1], strict=True),
            color=RUST if counts else INK,
            lw=2.6 if counts else 1.2,
            ls="-" if counts else (0, (1.5, 1.2)),
            zorder=1,
        )
    for x, y in sites:
        if (x, y) not in (PATH[0], PATH[-1]):
            up = 1 if (x * 7 + y * 5 + x * y) % 2 else -1
            axis.annotate(
                "",
                (x, y + 0.33 * up),
                (x, y - 0.33 * up),
                zorder=3,
                arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.9, mutation_scale=6.5, shrinkA=0, shrinkB=0),
            )
    axis.plot(*PATH[0], "o", ms=9, mfc="white", mec=INK, mew=1.2, zorder=4)
    axis.plot(*PATH[-1], "o", ms=9, mfc=INK, mec=INK, zorder=4)
    label(axis, -0.05, -0.62, "holon", ha="center")
    label(axis, 3, 2.33, "doublon", ha="center")
    label(axis, 0.75, -0.98, "solid: bonds that count", ha="left")
    axis.set(xlim=(-0.6, 4.6), ylim=(-1.1, 3.5))


def draw_bond_count(axis):
    """Panel b: line per bond in the raw shots."""
    axis.axhline(0, color=GRAY, lw=0.6)
    style = {0: dict(marker="o"), 4: dict(marker="o", mfc="white"), 8: dict(marker="x", mew=0.9)}
    for U, shift in ((0, 0), (4, -0.08), (8, 0.08)):
        rows = tables.read("bond_count.csv", U=U)
        axis.errorbar(
            [r["distance"] + shift for r in rows],
            [r["line_per_bond"] for r in rows],
            [r["error"] for r in rows],
            color=RUST,
            ms=3.6,
            lw=0.9,
            elinewidth=0.7,
            label=f"U = {U}",
            **style[U],
        )
    axis.legend(loc="upper left", handletextpad=0.4, borderpad=0.1, labelspacing=0.25, bbox_to_anchor=(0.02, 0.93))
    axis.set(
        xlim=(2.5, 10.5),
        ylim=(-0.0075, 0.0004),
        xticks=range(3, 11),
        xlabel="distance M",
        ylabel=r"$V_{hd}/(M-2)$",
        title=panel("b", "Raw samples, 6×6, t = 1.2"),
    )


def draw_comparison(axis):
    """Panel c: published lines with their 68% bands against the random model."""
    random = tables.lines("random_lines.csv", size=6, series="paper")
    published, lower, upper = (
        tables.lines("published_lines.csv", c, size=6, series="mitigated") for c in ("value", "lower", "upper")
    )

    def points(U_values, times):
        keys = [(6, flux, U, t) for flux in ("0", "pi") for U in U_values for t in times]
        x, y, low, high = (np.concatenate([d[k] for k in keys]) for d in (random, published, lower, upper))
        return x, y, np.abs([y - low, high - y])

    axis.plot([0, 0.13], [0, 0.13], color=INK, lw=0.7, zorder=4)
    x, y, _ = points((0, 4, 8), EARLY)
    axis.plot(x, y, ".", color=GRAY, ms=2.2, alpha=0.6, label="t ≤ 0.5")
    for U, style in (
        (8, dict(marker="x", ms=2.2, mew=0.4, alpha=0.5)),
        (4, dict(marker="o", mfc="white", ms=2.4, mew=0.6)),
        (0, dict(marker="o", ms=2.2, mew=0.5)),
    ):
        x, y, band = points((U,), LATE)
        if U < 8:
            axis.errorbar(x, y, band, fmt="none", ecolor=RUST, elinewidth=0.6, alpha=0.45, zorder=2)
        axis.plot(x, y, ls="", color=RUST, label=f"U = {U}", **style)
    handles, labels = axis.get_legend_handles_labels()
    axis.legend(handles[::-1], labels[::-1], loc="upper left", handletextpad=0.2, borderpad=0.1, labelspacing=0.25)
    axis.set(
        xlim=(0, 0.13),
        ylim=(0, 0.13),
        xticks=(0, 0.05, 0.1),
        yticks=(0, 0.05, 0.1),
        xlabel=r"$|V_{hd}|$, random bitstrings",
        ylabel=r"$|V_{hd}|$, published",
        title=panel("c", "Published against random"),
    )


def main():
    figure, axes = plt.subplots(1, 3, figsize=(7.05, 2.35), gridspec_kw=dict(width_ratios=(0.92, 1.05, 1.05)))
    draw_path(axes[0])
    draw_bond_count(axes[1])
    draw_comparison(axes[2])
    save(figure, "fig1")


if __name__ == "__main__":
    main()
