"""Figure 4: the line and the string contrast from the same samples of the Neel state with two holes.

Reads data/neel_lines.csv and data/string_contrast.csv.
"""

from common import GRAY, INK, RUST, label, panel, plt, save
from hdlines import tables

WINDOW = "0.3-0.5"
EXACT = dict(color=INK, marker="D", mfc="white", ms=4, lw=1.3)
HARDWARE = dict(color=RUST, marker="o", ms=3.8, lw=1.2)
RANDOM = dict(color=GRAY, marker="s", ms=3.6, lw=1, ls=(0, (3, 1.6)))


def draw(axis, x, rows, style):
    axis.errorbar(x, [r["value"] for r in rows], [r["error"] or 0 for r in rows], elinewidth=0.8, **style)


def main():
    figure, axes = plt.subplots(1, 3, figsize=(7.05, 2.45))
    for series, style in (("circuit", EXACT), ("mitigated", HARDWARE), ("random_paper", RANDOM)):
        choice = dict(size=4, U=0, window=WINDOW, series=series)
        draw(axes[0], range(3, 7), tables.read("neel_lines.csv", **choice), style)
        draw(
            axes[1],
            range(2, 5),
            tables.read("string_contrast.csv", **choice | dict(series="exact" if series == "circuit" else series)),
            style,
        )
    axes[0].set(
        xlim=(2.6, 6.4),
        ylim=(0, 0.055),
        xticks=range(3, 7),
        xlabel="distance M",
        ylabel=r"$|V_{hd}|$",
        title=panel("a", "Line, 4×4"),
    )
    label(axes[0], 2.75, 0.0475, "within 20%")
    axes[1].axhline(0, color=GRAY, lw=0.6)
    axes[1].set(
        xlim=(1.7, 4.4),
        ylim=(-0.075, 0.012),
        xticks=(2, 3, 4),
        xlabel="distance M",
        ylabel="string contrast",
        title=panel("b", "Contrast, 4×4"),
    )
    label(axes[1], 2.62, -0.0575, "exact circuit")
    label(axes[1], 1.98, -0.0165, "hardware", ha="left")
    label(axes[1], 1.8, 0.0045, "random bitstrings")
    n_sites = (16, 25, 36)
    axes[2].axhline(0, color=GRAY, lw=0.6)
    at_two = {
        s: [tables.read("string_contrast.csv", size=L, U=0, window=WINDOW, series=s, distance=2)[0] for L in (4, 5, 6)]
        for s in ("exact", "raw", "random_raw")
    }
    for series, style in (("exact", EXACT), ("raw", HARDWARE), ("random_raw", RANDOM)):
        draw(axes[2], n_sites, at_two[series], style)
    for n, exact, raw in zip(n_sites, at_two["exact"], at_two["raw"], strict=True):
        label(axes[2], n + 0.9, raw["value"] - 0.0062, f"{100 * raw['value'] / exact['value']:.0f}%")
    axes[2].set(
        xlim=(13, 41),
        ylim=(-0.075, 0.012),
        xticks=n_sites,
        xlabel="number of sites",
        ylabel="string contrast at M = 2",
        title=panel("c", "Raw samples"),
    )
    label(axes[2], 26, -0.0535, "exact circuit")
    save(figure, "fig4")


if __name__ == "__main__":
    main()
