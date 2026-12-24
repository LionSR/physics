"""Thermal averages of one hole in which every initial state reaches only a few other states.

The thermal state is a sum over initial states x of exp(-H/2T)|x>. By translation symmetry the hole can start at the origin. For limits
such as 2,1 the Hamiltonian acts only within the states that x reaches with at most two hops and one exchange. "all" has no limit. The sum
runs over a random share of all x, the same one for all limits.

usage: truncated.py <sites> <t'> <spins down> <out.npz> <part> <parts> <number of x> <hops,exchanges or all> ...
"""
import sys
import time

import numpy as np

from hole import BETAS, Torus, basis, half_evolution, hamiltonian_parts, observables, occupations, spectral_bounds


def reached(hops, exchange, starts, limits):
    """Zeros and ones [state, start]: the states within the given numbers of hops and exchanges of every start."""
    n_hops, n_exchanges = limits
    first = np.zeros((hops.shape[0], len(starts)))
    first[starts, np.arange(len(starts))] = 1
    row = [first]  # row[e]: states within the current number of hops and e exchanges
    for _ in range(n_exchanges):
        row.append((exchange @ row[-1] + row[-1] > 0).astype(float))
    for _ in range(n_hops):
        new = [(hops @ row[0] + row[0] > 0).astype(float)]
        for e in range(1, n_exchanges + 1):
            new.append((hops @ row[e] + row[e] + exchange @ new[-1] + new[-1] > 0).astype(float))
        row = new
    return row[-1]


def pattern(H):
    H = abs(H).tocsr()
    H.setdiag(0)
    H.eliminate_zeros()
    H.data[:] = 1.0
    return H


def main():
    sites, tprime, down, out, part, parts, count, *cases = sys.argv[1:]
    sites, tprime, down, part, parts, count, start = int(sites), float(tprime), int(down), int(part), int(parts), int(count), time.time()
    torus = Torus(sites)
    b = basis(sites, down)
    direct, exchange, two = hamiltonian_parts(torus.hopping(tprime), b)
    H = (direct + exchange + two).tocsr()
    n_down, n_up = occupations(b)
    hole = np.argmax(n_down + n_up == 0, axis=1)
    O = observables(torus, n_down, n_up)
    bounds = spectral_bounds(H)
    starts = np.flatnonzero(hole == 0)
    chosen = starts[np.random.default_rng(5).permutation(len(starts))[:count]]
    hops, flips = pattern(direct), pattern(exchange)
    result = dict(betas=BETAS, low=bounds[0], share=len(chosen) / len(starts))
    for case in cases:
        z, a, size = np.zeros(len(BETAS)), np.zeros((len(BETAS), len(O))), 0
        mine = chosen[part::parts]
        for k in range(0, len(mine), 16):
            x = mine[k:k + 16]
            allowed = np.ones((len(hole), len(x))) if case == "all" else reached(hops, flips, x, [int(c) for c in case.split(",")])
            first = np.zeros_like(allowed)
            first[x, np.arange(len(x))] = 1
            p = np.square(half_evolution(H, first, bounds, allowed)).sum(axis=2)
            z, a, size = z + p.sum(axis=1), a + p @ O.T, size + allowed.sum()
        result |= {f"z {case}": z, f"a {case}": a, f"size {case}": size / max(1, len(mine))}
    np.savez(out, **result)
    print(*sys.argv[1:], f"{time.time() - start:.0f} s", flush=True)


if __name__ == "__main__":
    main()
