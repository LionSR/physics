"""Wall time of the moments and of the windows on one core, for 60 sites and 30 steps at phase 0.4.

usage: OPENBLAS_NUM_THREADS=1 python code/src/timing.py <out.csv>
The times include the evolution, the averages after every step and the tables of 60 sites, but not
the compilation. The windows are evolved with windows.cc, which is first compared with circuit.py.
"""

import csv
import ctypes
import sys
import time

import numpy as np
from circuit import HOP, STEPS, exact, windows
from moments import library, moments, project

PHASE, SITES, REPETITIONS = 0.4, 60, 3
RANKS, WIDTHS = (48, 64, 72, 96, 128, 192, 256, 384), (12, 13, 14, 15)


def chain(lib, sites, phases):
    """The tables of `circuit.exact` in single precision, for one phase or one per step."""
    out = np.zeros((STEPS + 1, 2 * sites, 2 * sites))
    pointer = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    lib.evolve_window.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, pointer, pointer]
    lib.evolve_window.restype = None
    lib.evolve_window(sites, STEPS, HOP, np.broadcast_to(phases, STEPS).astype(float), out)
    return out


if __name__ == "__main__":
    first, second = library("moments.cc"), library("windows.cc")
    for sites in (9, 10):
        assert abs(chain(second, sites, PHASE) - exact(sites, PHASE)).max() < 1e-5
    solvers = {
        "moments": (RANKS, lambda rank: project(moments(first, SITES, PHASE, rank))),
        "cores": (WIDTHS, lambda width: windows(SITES, width, lambda w: chain(second, w, PHASE))),
    }
    rows = []
    for repetition in range(REPETITIONS):
        for method, (sizes, solve) in solvers.items():
            for size in sizes:
                begin = time.perf_counter()
                solve(size)
                rows.append((method, size, repetition, f"{time.perf_counter() - begin:.3f}"))
                print(*rows[-1], flush=True)
    with open(sys.argv[1], "w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(("method", "size", "repetition", "seconds"))
        out.writerows(rows)
