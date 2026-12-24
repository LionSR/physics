"""Holon-doublon lines in snapshots of two-dimensional Fermi-Hubbard experiments.

Samples are arrays of shape (shots, 2, sites) with entries 0 and 1. Index 0 of the
second axis holds the up spins, index 1 the down spins. Site (x, y) of an L x L
lattice has the number x * L + y.
"""

import os

# One thread per process. The scripts run several processes instead.
for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_name, "1")
