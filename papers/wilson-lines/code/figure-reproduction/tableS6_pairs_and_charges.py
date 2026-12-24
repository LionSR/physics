"""Supplementary Table 6: other spin pairs and charges on an open 4 x 3 lattice without hardware noise.

Lines for 1.0 <= t <= 1.2, summed over the distances 3 and 4, for all 123 arrangements. A sample without a pair counts
as zero. The random configurations share the densities, the on-site and all neighbour correlations of the exact states.
Ratios of single arrangements say little here, because some lines of the triplets nearly vanish at U = 0. The table
therefore gives the ratio of the mean lines, and the rms difference of the two lines over the mean exact line.
"""

import numpy as np
from common import print_table
from hdlines import tables
from tableS4_open_lattices import FLUXES

STATES = {
    ("singlets", "two_holes"): "singlets, two holes",
    ("singlets", "holon_doublon"): "singlets, holon and doublon",
    ("triplets", "two_holes"): "triplets, two holes",
    ("triplets", "holon_doublon"): "triplets, holon and doublon",
}
PAIRS = "singlets", "triplets"
INTERACTIONS = 4, 0


def lines(U, flux, pairs, charges, times=(1.0, 1.2), distances=(3, 4)):
    """Weights of the arrangements, exact lines and random lines."""
    rows = tables.read("arrangements.csv", U=U, flux=flux, pairs=pairs, charges=charges)
    rows = [r for r in rows if r["time"] in times and r["distance"] in distances]
    images = {r["arrangement"]: r["images"] for r in rows}
    sums = [
        [sum(r[column] for r in rows if r["arrangement"] == k) / len(times) for k in images]
        for column in ("exact_line", "random_line")
    ]
    weights = np.array(list(images.values())) / sum(images.values())
    return weights, *np.array(sums)


def ratio_and_difference(U, flux, state, times=(1.0, 1.2)):
    """Ratio of the mean lines and rms difference over the mean exact line, both in percent."""
    weights, exact, random = lines(U, flux, *state, times)
    mean = weights @ exact
    return 100 * weights @ random / mean, 100 * (weights @ (random - exact) ** 2) ** 0.5 / abs(mean)


def rows():
    """(interaction, name, values) in the order of the paper: two ratios, without and with flux, and two differences."""
    return [
        (U, name, np.array([ratio_and_difference(U, flux, state) for flux in FLUXES]).T.ravel().tolist())
        for U in INTERACTIONS
        for state, name in STATES.items()
    ]


def main():
    header = ["", "%", "ratio, no flux", "ratio, flux pi", "rms, no flux", "rms, flux pi"]
    print_table("tableS6", header, [[f"U = {U}", name, *[f"{v:.1f}" for v in values]] for U, name, values in rows()])


if __name__ == "__main__":
    main()
