"""Two controls quoted in the supplement. Takes a few minutes on one core.

usage: OPENBLAS_NUM_THREADS=1 python code/src/controls.py

data/windows.csv: windows for free fermions, and for phases whose sign alternates from step to step.
data/continuous.csv: the circuit against the Hubbard model in continuous time on 10 sites.
"""

import numpy as np
from circuit import STEPS, evolve, free, neel, rmse, table, windows
from moments import library
from tables import write
from timing import chain

SITES = 60


def errors(x, y):
    return [f"{v:.6f}" for v in rmse(x, y)]


def window_controls():
    i = np.arange(0, 2 * SITES, 2)
    double = lambda x: f"{x[STEPS][i, i + 1].mean():.3f}"  # doubly occupied sites per site after the last step
    exact = free(SITES)
    rows = [("", 0.0, width, "exact", *errors(windows(SITES, width, free), exact), double(exact)) for width in (14, 16, 18, 20, 24)]
    lib = library("windows.cc")
    for sign, factor in (("fixed", 1), ("alternating", -1)):
        for phase in (0.4, 0.8, 1.5708):
            phases = phase * float(factor) ** np.arange(STEPS)
            narrow, wide = (windows(SITES, width, lambda w: chain(lib, w, phases)) for width in (13, 15))
            rows.append((sign, phase, 13, "15 sites", *errors(narrow, wide), double(wide)))
    write("windows.csv", ("sign", "phase", "width", "reference", "occupations", "pairs", "double_occupancy"), rows)


def continuous_time():
    vacancy = (0, 2, 6, 8), (1, 3, 5, 7, 9)  # the state of Fig. S9 in arXiv:2605.04025v2
    rows = []
    for name, occupied, u, step in (("Neel", neel(10), 2, 0.2), ("vacancy", vacancy, 10, 0.15), ("vacancy", vacancy, 15, 0.15)):

        def run(u, parts):
            states = evolve(10, [u * step / parts] * (STEPS * parts), step / parts, occupied)
            return np.array([table(s, 10, occupied) for t, s in enumerate(states) if t % parts == 0])

        circuit = run(u, 1)
        for other in (u, np.pi / step - u):
            rows.append((name, u, step, f"{other:.2f}", *errors(circuit, run(other, 40))))
    write("continuous.csv", ("initial_state", "U_circuit", "step", "U_continuous", "occupations", "pairs"), rows)


if __name__ == "__main__":
    window_controls()
    continuous_time()
