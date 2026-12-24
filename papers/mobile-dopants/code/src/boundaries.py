"""Thermal averages of one hole without most of the paths around the torus.

On a small torus the hole can return to its start by a path around the torus, which does not happen on a large lattice. An antiperiodic
boundary changes the sign of every path that crosses it an odd number of times. The sum over periodic and antiperiodic boundaries in both
directions therefore keeps only the paths that cross each of them an even number of times. The exchange of spins is not affected on 16 and
20 sites. On 12 sites some pairs of sites have two bonds, one of them across a border, so their exchange depends on the boundary.
Random vectors stand for the sum over all states, the same ones for every boundary.

usage: boundaries.py run <sites> <t'> <spins down> <vectors> <seed> <out.npz>
       boundaries.py table <raw folder> <out.csv>                     files b<sites>_<t'>_<spins down>_<seed>.npz
"""
import glob
import sys
import time

import numpy as np

from hole import BETAS, NAMES, Torus, basis, connected, half_evolution, hamiltonian_parts, observables, occupations, spectral_bounds
from tables import write

BOUNDARIES = {"pp": (1, 1), "ap": (-1, 1), "pa": (1, -1), "aa": (-1, -1)}
SQUARE = (16, 20)  # a quarter turn maps the supercell on itself, so "pa" gives the same averages as "ap"


def run(sites, tprime, down, vectors, seed, out):
    torus, b = Torus(sites), basis(sites, down)
    O = observables(torus, *occupations(b))
    result = {}
    for name, signs in BOUNDARIES.items():
        if name == "pa" and sites in SQUARE:
            continue
        H = sum(hamiltonian_parts(torus.hopping(tprime, signs), b)).tocsr()
        bounds, rng = spectral_bounds(H), np.random.default_rng([sites, down, seed])
        a = []
        for _ in range(vectors):
            v = rng.normal(size=H.shape[0])
            p = np.square(half_evolution(H, v / np.linalg.norm(v), bounds)) * H.shape[0]
            a.append(np.column_stack([p.sum(axis=1), p @ O.T]))
        result |= {f"low {name}": bounds[0], f"a {name}": np.array(a)}  # [vector, beta, norm and observables]
    np.savez(out, **result)


def table(folder, out):
    rows, rng = [], np.random.default_rng(0)
    for sites in (12, 16, 20):
        for tprime in ("0.14", "-0.14"):
            sectors = []  # one entry per number of spins down below one half: {boundary: (low, a)}
            for down in range(sites // 2):
                files = [np.load(f) for f in sorted(glob.glob(f"{folder}/b{sites}_{tprime}_{down}_*.npz"))]
                sectors.append({k: (float(files[0][f"low {k}"]), np.concatenate([x[f"a {k}"] for x in files])) for k in BOUNDARIES if f"a {k}" in files[0]})
                assert all(np.isclose(float(x[f"low {k}"]), low) for x in files for k, (low, _) in sectors[-1].items())
            low = min(e for s in sectors for e, _ in s.values())

            def average(names, draws):
                total = 0.0
                for s, i in zip(sectors, draws):
                    for name in names:
                        e, a = s[name if name in s else "ap"]
                        total = total + np.exp(-BETAS * (e - low))[:, None] * a[i].mean(axis=0)
                return np.array([connected(x[1:] / x[0]) for x in total])

            boot = [[rng.integers(0, len(s["pp"][1]), len(s["pp"][1])) for s in sectors] for _ in range(200)]
            for case, names in (("periodic", ["pp"]), ("mean", list(BOUNDARIES))):
                value, error = average(names, [slice(None)] * len(sectors)), np.std([average(names, d) for d in boot], axis=0)
                for b, beta in enumerate(BETAS):
                    for k, name in enumerate(NAMES):
                        rows.append(dict(sites=sites, tprime=tprime, T=round(1 / beta, 4), boundary=case, observable=name,
                                         value=round(value[b, k], 5), error=round(error[b, k], 5)))
    write(out, rows)


if __name__ == "__main__":
    start = time.time()
    if sys.argv[1] == "run":
        sites, tprime, down, vectors, seed = (f(x) for f, x in zip((int, float, int, int, int), sys.argv[2:7]))
        run(sites, tprime, down, vectors, seed, sys.argv[7])
    else:
        table(*sys.argv[2:])
    print(*sys.argv[1:], f"{time.time() - start:.0f} s", flush=True)
