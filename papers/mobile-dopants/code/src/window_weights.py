"""Exact thermal weights log <x|exp(-H/T)|x> of all occupation states x of small open windows of the t-t' Hubbard lattice.

The state of a site is down + 2 up (0 empty, 3 doubly occupied). The code of a window has base 4 with site 0 lowest, and site (i, j) of an
a x b window has the number b i + j.

usage: window_weights.py <t'> <U> <out.npz> <shapes, for example 1x1,1x2,2x2,2x3,3x3>
"""
import sys
import time

import gaussianx as ng
import numpy as np
import scipy.linalg
from gaussianx import ed

BETAS = np.array([2.0, 2.5, 3.0, 3.5, 4.0])


def window_hopping(a, b, tprime):
    """Hopping matrix of the infinite lattice restricted to a window of a x b sites."""
    lattice = ng.lattice.PeriodicLattice.square(8, 8)
    h = sum(np.asarray(lattice.displaced_hopping(d, t)) for d, t in (((1, 0), 1.0), ((0, 1), 1.0), ((1, 1), tprime), ((1, -1), tprime)))
    sites = [np.asarray(lattice.translate((x, y)))[0] for x in range(a) for y in range(b)]
    return h[np.ix_(sites, sites)]


def table(a, b, tprime, u):
    sites = a * b
    H = ng.operator.Hubbard(window_hopping(a, b, tprime), u)
    out = np.full((len(BETAS), 4**sites), np.nan)
    place = 4 ** np.arange(sites)
    for down in range(sites + 1):
        for up in range(down, sites + 1):
            block = ed.to_quspin_hamiltonian(H, n_particles=(down, up), dtype=np.float64)
            n_down, n_up = np.split(ed.basis_occupations(block.basis).astype(int), 2, axis=1)
            e, v = scipy.linalg.eigh(block.toarray(), driver="evd", overwrite_a=True)
            log_w = (np.log(v**2 @ np.exp(-np.multiply.outer(e - e[0], BETAS))) - BETAS * e[0]).T
            out[:, (n_down + 2 * n_up) @ place] = log_w
            out[:, (n_up + 2 * n_down) @ place] = log_w
    assert np.isfinite(out).all()
    return out


if __name__ == "__main__":
    tprime, u, path = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
    result = {}
    for shape in sys.argv[4].split(","):
        start = time.time()
        result[shape] = table(*(int(c) for c in shape.split("x")), tprime, u)
        print(shape, f"{time.time() - start:.0f} s", flush=True)
    np.savez(path, betas=BETAS, tp=tprime, u=u, **result)
