"""Table 2: line of random configurations with the local averages of an exact state, in percent of the exact line.

The rows are selected from Supplementary Tables 4 to 6.
"""

import tableS5_clusters
import tableS6_pairs_and_charges
from common import print_table
from results import cluster_line
from tableS4_open_lattices import FLUXES, share


def rows():
    """(name, percentages) in the order of the paper. The last row holds the smallest and largest value at distances 3 and 4."""
    clusters = [values for _, values in tableS5_clusters.rows(cluster_line)]
    ratios = [values[1] for values in clusters], [values[3] for values in clusters if len(values) > 3]
    return [
        *[(f"$U={U}$", [100 * share("main", U, flux, "line") for flux in FLUXES]) for U in (4, 8)],
        *[(name, values[:2]) for U, name, values in tableS6_pairs_and_charges.rows() if U == 4],
        ("range over clusters", [f(r) for r in ratios for f in (min, max)]),
    ]


def main():
    *states, (name, (near, near_max, far, far_max)) = rows()
    table = [[state, *[f"{v:.0f}" for v in values]] for state, values in states]
    table.append([name, f"{near:.0f} to {near_max:.0f}", f"{far:.0f} to {far_max:.0f}"])
    print_table("table02", ["%", "no flux, or distance 3", "flux pi, or distance 4"], table)


if __name__ == "__main__":
    main()
