"""Figure 3: exact states of the open 5 x 4 lattice at U = 0, 4 and 8 against random configurations.

Reads data/open_lattice_lines.csv and open_lattice_random.csv. All values are averages over 0.6 <= t <= 1.2 and over
pairs. The random configurations share the densities and either all neighbour correlations or all pair correlations.
The printed lines and differences have their sign. The lower panels show the differences of the magnitudes, which have
the opposite sign. The last column is the number of pairs in the exact state divided by that in the random configurations.
"""

import numpy as np

from common import BLUE, GRAY, INK, label, panel, plt, print_table, save
from results import open_line

DISTANCES = np.arange(3, 8)
FLUXES = {"0": dict(color=INK, marker="o"), "pi": dict(color=BLUE, marker="D")}
DASHED = (0, (3, 1.6))


def main():
    figure, axes = plt.subplots(2, 3, figsize=(7.05, 3.9), sharex=True, sharey="row", height_ratios=(1.35, 1))
    rows, header = (
        [],
        ("U", "flux", "M", "exact", "random", "all pairs", "exact - random", "exact - all pairs", "pairs exact/random"),
    )
    for k, U in enumerate((0, 4, 8)):
        top, bottom = axes[:, k]
        for flux, style in FLUXES.items():
            (exact, error), (random, random_error), (pairs, pairs_error) = (
                open_line(U, flux, "per_pair", c) for c in (None, "all_neighbours", "all_pairs")
            )
            top.plot(DISTANCES, -random, color=style["color"], lw=1.2)
            top.errorbar(DISTANCES, -exact, error, lw=0, elinewidth=0.9, ms=3.8, **style)
            rest = np.hypot(error, random_error)
            bottom.errorbar(DISTANCES, random - exact, rest, lw=1.2, elinewidth=0.9, ms=3.4, **style)
            bottom.plot(DISTANCES, pairs - exact, color=style["color"], lw=1, ls=DASHED)
            number = open_line(U, flux, "pairs")[0] / open_line(U, flux, "pairs", "all_neighbours")[0]
            rows += [
                (U, flux, M, *(f"{v:.4f}({1e4 * e:.0f})" for v, e in values), f"{number[i]:.3f}")
                for i, M in enumerate(DISTANCES)
                for values in [
                    (
                        (exact[i], error[i]),
                        (random[i], random_error[i]),
                        (pairs[i], pairs_error[i]),
                        (exact[i] - random[i], rest[i]),
                        (exact[i] - pairs[i], np.hypot(error[i], pairs_error[i])),
                    )
                ]
            ]
        top.set_title(panel("abc"[k], f"U = {U}"))
        bottom.axhline(0, color=GRAY, lw=0.6)
        bottom.set(xlabel="distance M", xticks=DISTANCES)
    axes[0, 0].set(ylabel=r"$|V_{hd}|$ per pair", ylim=(0, None))
    axes[1, 0].set(ylabel=r"$|\mathrm{exact}|-|\mathrm{random}|$")
    label(axes[0, 0], 4.15, 0.066, "flux π", BLUE)
    label(axes[0, 0], 5.35, 0.021, "no flux")
    label(axes[1, 1], 3.0, -0.0098, "solid: neighbours fixed")
    label(axes[1, 1], 3.0, -0.0132, "dashed: all pairs fixed")
    save(figure, "fig3")
    print_table("fig3", header, rows)


if __name__ == "__main__":
    main()
