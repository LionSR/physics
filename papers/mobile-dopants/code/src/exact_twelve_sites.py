"""Twelve sites: thermal averages of the Hubbard model from random vectors in the blocks of momentum and particle numbers of QuSpin.

usage: exact_twelve_sites.py <electrons> <t'> <U> <worker> <workers> <random vectors per block> <out.npz>
"""
import sys
import time

import numpy as np
from gaussianx import ed

from hole import POINT_GROUP
from twelve_sites import BETAS, model

SITES = 12


def lanczos(A, v, steps=90):
    """Tridiagonal matrix and Krylov basis with full reorthogonalization."""
    Q = np.zeros((min(steps, len(v)), len(v)), complex)
    a, b = np.zeros(len(Q)), np.zeros(len(Q))
    Q[0] = v / np.linalg.norm(v)
    for k in range(len(Q)):
        w = A @ Q[k]
        a[k] = np.vdot(Q[k], w).real
        for _ in range(2):
            w -= Q[: k + 1].T @ (Q[: k + 1].conj() @ w)
        b[k] = np.linalg.norm(w)
        if k + 1 == len(Q) or b[k] < 1e-10:
            return a[: k + 1], b[:k], Q[: k + 1]
        Q[k + 1] = w / b[k]


def observables(down, up, lattice):
    """Diagonal observables of all basis states, averaged over translations and the eight point operations.

    Names that start with `free` are the same observables restricted to states without a doublon.
    """
    m, charge = up - down, {"hole": (1 - up) * (1 - down), "doublon": up * down}
    shift = lambda g, r: np.asarray(lattice.translate(tuple(int(x) for x in g @ np.array(r))))
    mean = lambda weight, a, b: np.mean([(weight * m[:, shift(g, a)] * m[:, shift(g, b)]).mean(axis=1) for g in POINT_GROUP], axis=0)
    out = {name: mean(1.0, (0, 0), d) for name, d in (("C10", (1, 0)), ("C11", (1, 1)), ("C20", (2, 0)))}
    for kind, n in charge.items():
        out[kind] = n.mean(axis=1).astype(float)
        for name, a, b in (("nn", (1, 1), (1, 0)), ("edge", (1, 0), (0, 1)), ("opposite", (1, 0), (-1, 0))):
            out[f"{kind} {name}"] = mean(n, a, b)
    free = (up * down).sum(axis=1) == 0
    out |= {"free": free.astype(float)} | {f"free {name}": free * x for name, x in out.items()}
    return list(out), np.array(list(out.values()))


def main():
    electrons, tprime, u, worker, workers, vectors, out = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), *map(int, sys.argv[4:7]), sys.argv[7]
    start = time.time()
    lattice, H, _ = model(tprime, u)
    blocks = [(d, k) for d in range(max(0, electrons - SITES), electrons // 2 + 1) for k in range(SITES // 2 + 1)]
    blocks = blocks[worker::workers] if workers <= len(blocks) else [blocks[worker % len(blocks)]]
    rng = np.random.default_rng([electrons, int(1000 * abs(tprime)), int(tprime < 0), worker])
    rows = []
    for d, k in blocks:
        block = ed.to_quspin_hamiltonian(H, n_particles=(d, electrons - d), kblock=(lattice.translate((1, 0)), k), dtype=np.complex128)
        if not block.Ns:
            continue
        A = block.tocsr()
        names, O = observables(*np.split(ed.basis_occupations(block.basis), 2, axis=1), lattice)
        weight = (1 if k in (0, SITES // 2) else 2) * (1 if 2 * d == electrons else 2)
        if block.Ns <= 1500:  # full spectrum
            e, v = np.linalg.eigh(A.toarray())
            g = np.exp(-np.multiply.outer(BETAS, e - e[0]))
            rows.append((d, k, np.log(weight) - BETAS * e[0], g.sum(axis=1), np.stack([g @ (abs(v.T) ** 2 @ o) for o in O], axis=1)))
            continue
        for _ in range(vectors):
            v = rng.normal(size=block.Ns) + 1j * rng.normal(size=block.Ns)
            a, b, Q = lanczos(A, v / np.linalg.norm(v))
            e, s = np.linalg.eigh(np.diag(a) + np.diag(b, 1) + np.diag(b, -1))
            p = np.array([abs(Q.T @ (s @ (np.exp(-beta / 2 * (e - e[0])) * s[0]))) ** 2 for beta in BETAS])
            rows.append((d, k, np.log(weight) - BETAS * e[0], block.Ns * p.sum(axis=1), block.Ns * p @ O.T))
    if not rows:  # the fully polarized states exist at zero momentum only
        return
    d, k, shift, z, num = zip(*rows)
    np.savez(out, betas=BETAS, names=names, d=d, k=k, shift=shift, z=z, num=num)
    print(*sys.argv[1:], len(rows), "vectors", f"{time.time() - start:.0f} s", flush=True)


if __name__ == "__main__":
    main()
