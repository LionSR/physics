"""Can one determinant of spins move a hole in the frame of the hole?

In this frame a hop of the hole by d is a permutation of all spins. Its expectation value in a product of two Slater determinants
(spin up and spin down) is a product of two determinants. This script draws random spin configurations and computes this value and its
derivative with respect to all rotations of occupied into empty orbitals. It also prints the average over all spin configurations.

usage: one_determinant.py [out.csv]
"""
import csv
import sys
from itertools import product

import numpy as np


def hop(size, d):
    """Permutation matrix of the spins on a size x size torus when the hole at the origin hops by d. Rows: new sites."""
    sites = [r for r in product(range(size), repeat=2) if r != (0, 0)]
    index = {r: k for k, r in enumerate(sites)}
    P = np.zeros((len(sites), len(sites)))
    for x, y in sites:
        if (x, y) == (d[0] % size, d[1] % size):
            new = (-d[0]) % size, (-d[1]) % size  # this spin takes the old place of the hole
        else:
            new = (x - d[0]) % size, (y - d[1]) % size
        P[index[new], index[x, y]] = 1
    return P


def overlap(P, occupied):
    """det(F^T P F) for the occupied sites F of one spin species, and the norm of its derivative."""
    A = P[np.ix_(occupied, occupied)]
    u, s, vt = np.linalg.svd(A)
    minors = np.array([np.prod(np.delete(s, k)) for k in range(len(s))])
    adjugate = np.linalg.det(u) * np.linalg.det(vt) * (vt.T * minors) @ u.T
    empty = np.setdiff1d(np.arange(len(P)), occupied)
    return np.linalg.det(A), np.linalg.norm(P[np.ix_(empty, occupied)] @ adjugate)


def cycles(P):
    target, seen, count = P.argmax(axis=0), set(), 0
    for k in range(len(P)):
        count += k not in seen
        while k not in seen:
            seen.add(k)
            k = target[k]
    return count


def main():
    rng = np.random.default_rng(0)
    rows = []
    for size in (4, 6, 8):
        for d in ((1, 0), (1, 1)):
            P = hop(size, d)
            moving = growing = 0
            for _ in range(2000):
                up = rng.random(len(P)) < 0.5
                (a, da), (b, db) = (overlap(P, np.flatnonzero(s)) for s in (up, ~up))
                moving += abs(a * b) > 1e-9
                growing += np.hypot(da * b, db * a) > 1e-9
            rows.append(dict(size=size, hop=f"({d[0]},{d[1]})", configurations=2000, nonzero_hopping=moving, nonzero_derivative=growing,
                             log2_of_average=cycles(P) - len(P)))
            print(rows[-1])
    if len(sys.argv) > 1:
        with open(sys.argv[1], "w", newline="") as f:
            w = csv.DictWriter(f, rows[0], lineterminator="\n")
            w.writeheader()
            w.writerows(rows)


if __name__ == "__main__":
    main()
