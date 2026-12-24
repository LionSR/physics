"""Table 1: errors of the late-time lines of the 72-qubit experiment, in percent of the reference line."""

from common import print_table
from hdlines.lattice import LATE
from results import deviation, exact, measured, published, random, tensor

LATTICES = [(L, flux) for L in (6, 5) for flux in ("0", "pi")]
# Every line is compared with its own target: the Trotter circuit, or continuous time for the tensor network.
AGAINST_EXACT = (
    ("published", published, "circuit"),
    ("tensor network", tensor, "continuous"),
    ("random bitstrings", random["paper"], "circuit"),
    ("measured samples, all neighbours", measured["all"], "circuit"),
    ("random bitstrings, all neighbours", random["all_neighbours"], "circuit"),
)


def rows():
    """(name, percentages) in the order of the paper. The first three rows compare random bitstrings with the published line."""

    def percent(line, reference, U):
        return [100 * deviation(line, reference, L, flux, U, LATE) for L, flux in LATTICES]

    return [(f"$U={U}$", percent(random["paper"], published, U)) for U in (0, 4, 8)] + [
        (name, percent(line, exact[target], 0)) for name, line, target in AGAINST_EXACT
    ]


def main():
    header = ["%", *[f"{L}x{L}, flux {flux}" for L, flux in LATTICES]]
    print_table("table01", header, [[name, *[f"{v:.0f}" for v in values]] for name, values in rows()])


if __name__ == "__main__":
    main()
