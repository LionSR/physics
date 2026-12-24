"""Supplementary Table 4: lines of random configurations over exact lines, in percent, for open lattices without hardware noise.

The random configurations share the densities, the on-site and all neighbour correlations of the exact states. Both
lines are summed over the distances and averaged over 0.6 <= t <= 1.2.
"""

import numpy as np

from common import print_table, with_spread
from hdlines import tables
from results import open_line

FLUXES = "0", "pi"
STATES = {"main": r"$5\times4$", "corners": "corners", "centre": "centre"}


def share(state, U, flux, column, constraints="all_neighbours", window=(0.6, 1.2)):
    """Random over exact line of one initial state on 5 x 4 sites."""
    random, exact = (open_line(U, flux, column, c, window, state)[0].sum() for c in (constraints, None))
    return random / exact


def all_arrangements(U, flux, column):
    """The same ratio for every arrangement of two holes and five singlets on 4 x 3 sites, and how many mirror images
    each of them stands for."""
    rows = tables.read("arrangements.csv", U=U, flux=flux, pairs="singlets", charges="two_holes")
    kinds = {r["arrangement"]: r["images"] for r in rows}
    ratios = []
    for kind in kinds:
        random, exact = (sum(r[f"{s}_{column}"] for r in rows if r["arrangement"] == kind) for s in ("random", "exact"))
        ratios.append(random / exact)
    return np.array(ratios), np.array(list(kinds.values()))


def mean_and_spread(ratios, weights):
    mean = np.average(ratios, weights=weights)
    return float(mean), float(np.average((ratios - mean) ** 2, weights=weights) ** 0.5)


def rows():
    """(name, values in percent) in the order of the paper. A pair of numbers is a mean and a standard deviation."""
    columns = [(column, flux) for column in ("line", "per_pair") for flux in FLUXES]
    found = [
        (f"{name}, $U={U}$", [100 * share(state, U, flux, column) for column, flux in columns])
        for state, name in STATES.items()
        for U in ((0, 4, 8) if state == "main" else (0, 4))
    ]
    for U in (0, 4, 8):
        values = [mean_and_spread(*all_arrangements(U, flux, column)) for column, flux in columns]
        found.append((rf"$4\times3$, $U={U}$", [(100 * mean, 100 * spread) for mean, spread in values]))
    return found


def main():
    header = ["%", "per sample, no flux", "per sample, flux pi", "per pair, no flux", "per pair, flux pi"]
    print_table("tableS4", header, [[name, *map(with_spread, values)] for name, values in rows()])


if __name__ == "__main__":
    main()
