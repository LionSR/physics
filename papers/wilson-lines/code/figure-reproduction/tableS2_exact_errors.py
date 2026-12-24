"""Supplementary Table 2: errors at U = 0 against the exact line."""

from common import print_table
from hdlines.lattice import EARLY, LATE
from results import SETS, deviation, exact, measured, published, random, tensor

# Every line is compared with its own target: the Trotter circuit, or continuous time for the tensor network.
COLUMNS = (
    ("published", published, "circuit"),
    ("tensor network", tensor, "continuous"),
    ("random", random["paper"], "circuit"),
    ("all neighbours", measured["all"], "circuit"),
)


def rows():
    """{(size, flux): [(late, early) for every column]}."""
    return {
        (L, flux): [
            tuple(deviation(line, exact[target], L, flux, 0, times) for times in (LATE, EARLY))
            for _, line, target in COLUMNS
        ]
        for L, flux in SETS
    }


def main():
    print_table(
        "tableS2",
        ["lattice", *[name for name, _, _ in COLUMNS]],
        [
            [f"{L}x{L}, flux {flux}", *[f"{late:.2f} ({early:.2f})" for late, early in values]]
            for (L, flux), values in rows().items()
        ],
    )


if __name__ == "__main__":
    main()
