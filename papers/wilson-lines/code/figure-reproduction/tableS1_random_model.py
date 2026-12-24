"""Supplementary Table 1: deviation between a line and the random model that shares its densities and neighbour correlations.

There are no published local values of the tensor network for 6 x 6 sites with flux at U = 8, so
this model does not exist.
"""

from common import print_table
from hdlines.lattice import EARLY, LATE
from results import NAMES, SETS, deviation, exact, published, random, tensor


def rows():
    """(block, lattice and flux, [(late, early) for U = 0, 4, 8]) in the order of the paper."""
    blocks = (
        ("published, error-mitigated", random["paper"], published, (0, 4, 8)),
        ("tensor network", random["tensor_network"], tensor, (0, 4, 8)),
        ("exact circuit", random["all_neighbours"], exact["circuit"], (0,)),
    )
    return [
        (
            block,
            NAMES[L, flux],
            [
                tuple(deviation(model, line, L, flux, U, times) for times in (LATE, EARLY))
                for U in U_values
                if (L, flux, U, 1.0) in model
            ],
        )
        for block, model, line, U_values in blocks
        for L, flux in SETS
    ]


def main():
    print_table(
        "tableS1",
        ["line", "lattice", "U = 0", "U = 4", "U = 8"],
        [
            [
                block,
                name.replace(r"$5\times5$", "5x5").replace(r"$6\times6$", "6x6").replace(r"$\pi$", "pi"),
                *([f"{late:.2f} ({early:.2f})" for late, early in values] + ["", ""])[:3],
            ]
            for block, name, values in rows()
        ],
    )


if __name__ == "__main__":
    main()
