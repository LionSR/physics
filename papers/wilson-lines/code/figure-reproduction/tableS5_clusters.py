"""Supplementary Table 5: the trapped-ion state at U = 4 on 20-site clusters against random configurations, for 1 <= t <= 2.

The random configurations share the densities, the on-site and all neighbour correlations of the exact states.
Figure 5d shows the numbers of the first block, where a sample without a pair counts as zero.
"""

from common import print_table, with_spread
from results import LARGER, cluster_line, cluster_line_with_pair

U = 4
NAMES = {"5x4": "0, 1", "5x4 i": "0, $i$", "(5,1) i": "1, $i$", "(5,2)": "2, 1"}  # shift and phase at the boundary
BLOCKS = {"all samples": cluster_line, "samples with a pair": cluster_line_with_pair}


def rows(line_of):
    """(name, values): exact line times 10^4 with its error, random over exact line in percent, share of the growth."""
    found = []
    for shape, name in NAMES.items():
        lines, values = [], []
        for M in (3, 4) if shape in LARGER else (3,):
            (exact, error), (random, _) = (line_of(U, shape, M, constraints=c) for c in (None, "all_neighbours"))
            lines.append((exact, random))
            values += [(1e4 * exact, 1e4 * error), 100 * random / exact]
        if shape in LARGER:
            (exact, random), (exact_far, random_far) = lines
            values.append(100 * (random_far - random) / (exact_far - exact))
        found.append((name, values))
    return found


def main():
    header = ["average", "shift, phase", "exact, M = 3", "random, %", "exact, M = 4", "random, %", "growth, %"]
    found = [(block, *row) for block, line_of in BLOCKS.items() for row in rows(line_of)]
    print_table("tableS5", header, [[block, name, *map(with_spread, v), *[""] * (5 - len(v))] for block, name, v in found])


if __name__ == "__main__":
    main()
