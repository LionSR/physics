"""Thermal weights of the spins around a hole, for a mobile and for a pinned hole.

The weight of a spin state s is w(s) = <0,s| exp(-H/T) |0,s>, where 0 is the position of the hole. For the pinned hole the hops are left
out. The weights are computed on a torus or on a small open cluster centred on the hole (`cross`: 5 sites, `square`: 3 x 3 sites, `diamond`: 13 sites).

usage: weights.py torus <sites> <t'> <spins down> <mobile|pinned> <part> <parts> <out.npz>
       weights.py cluster <cross|square|diamond> <t'> <out.npz>
"""
import sys
import time

import numpy as np

from hole import BETAS, Torus, basis, cluster_hopping, half_evolution, hamiltonian_parts, occupations, spectral_bounds


def weights(h, origin, down, mobile, part=0, parts=1):
    """Codes of the spin states (bit i: spin up at site i) and their log w [state, beta], for the hole at `origin`."""
    if mobile:
        b = basis(len(h), down)
        H = sum(hamiltonian_parts(h, b)).tocsr()
        n_down, n_up = occupations(b)
        starts = np.flatnonzero((n_down + n_up)[:, origin] == 0)
        codes = n_up[starts].astype(np.int64) @ (1 << np.arange(len(h)))
    else:  # a pinned hole leaves a spin model on the other sites
        others = np.delete(np.arange(len(h)), origin)
        b = basis(len(others), down, holes=0)
        H = hamiltonian_parts(h[np.ix_(others, others)], b)[1].tocsr()
        starts = np.arange(H.shape[0])
        codes = occupations(b)[1].astype(np.int64) @ (1 << others)
    mine = np.arange(len(starts))[part::parts]
    log_w = np.zeros((len(mine), len(BETAS)))
    if H.shape[0] <= 60:
        e, v = np.linalg.eigh(H.toarray())
        log_w = np.log(v[starts[mine]] ** 2 @ np.exp(-np.multiply.outer(e - e[0], BETAS))) - BETAS * e[0]
        return codes[mine], log_w
    bounds = spectral_bounds(H)
    for k in range(0, len(mine), 16):
        x = starts[mine[k:k + 16]]
        first = np.zeros((H.shape[0], len(x)))
        first[x, np.arange(len(x))] = 1
        for i, psi in enumerate(half_evolution(H, first, bounds)):
            log_w[k:k + 16, i] = np.log(np.square(psi).sum(axis=0)) - BETAS[i] * bounds[0]
    return codes[mine], log_w


def main():
    start = time.time()
    if sys.argv[1] == "torus":
        sites, tprime, down, mode, part, parts, out = sys.argv[2:]
        codes, log_w = weights(Torus(int(sites)).hopping(float(tprime)), 0, int(down), mode == "mobile", int(part), int(parts))
        np.savez(out, codes=codes, log_w=log_w)
    else:
        shape, tprime, out = sys.argv[2:]
        h, origin = cluster_hopping(shape, float(tprime))
        tables = {}
        for mode in ("mobile", "pinned"):
            tables[mode] = np.full((1 << len(h), len(BETAS)), np.nan)
            for down in range(len(h)):
                codes, log_w = weights(h, origin, down, mode == "mobile")
                tables[mode][codes] = log_w
        np.savez(out, **tables)
    print(*sys.argv[1:], f"{time.time() - start:.0f} s", flush=True)


if __name__ == "__main__":
    main()
