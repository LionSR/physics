"""The preparation and the freezing of the lattice in the complete Hubbard model, for 3 x 3 sites or fewer.

usage: freezing.py Lx Ly high start output.npz [workers]

The same preparation as in `preparation.py ramp`, but the Hamiltonian contains t_x, t_y, U and the offset themselves and the states contain doubly occupied sites.
At the end of the ramp both depths of the lattice rise to 43.5 recoil energies within 1.5 ms. The article does not give the shape of this last ramp, so there are
two versions: the depths rise linearly or exponentially. At most six sites are empty. The start is an exact thermal state of separate chains, except for states
with a weight below 1e-5.
For each number of up and down atoms (keys) and each stage the output contains the sums over the configurations of the weight, the number of doubly occupied sites,
the empty sites, their products for two sites, the products of two spins, and the doubly occupied sites.
"""
import itertools
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from quspin.tools.evolution import expm_multiply_parallel
from scipy.sparse import diags

from columns import hop, occupations
from complete_model import blocks, reflections
from lattice import FREEZE, OFFSET, RAMP, U, couplings
from preparation import BEFORE

STEP, FREEZE_STEP, SMALLEST, MOST_HOLES = 0.1, 0.01, 1e-5, 6
STAGES = ("start", "end of the ramp", "frozen linearly", "frozen exponentially")


def evolve(states, H, times, schedule):
    for a, b in itertools.pairwise(times):          # couplings in the middle of every step
        states = expm_multiply_parallel(H(*schedule((a + b) / 2)), a=-2j * np.pi * (b - a)).dot(np.ascontiguousarray(states))
    return states


def sector(job):
    Lx, Ly, high, up, down, temperature = job
    N, twice, images = Lx * Ly, 1 if up == down else 2, reflections(Lx, Ly)
    total = np.zeros((len(STAGES), 2 + 2 * N + 2 * N**2))
    for basis in blocks(Lx, Ly, up, down):
        X = hop(basis, 1.0, [(y * Lx + x, y * Lx + x + 1) for y in range(Ly) for x in range(Lx - 1)]).tocsr()
        Y = hop(basis, 1.0, [(y * Lx + x, (y + 1) * Lx + x) for y in range(Ly - 1) for x in range(Lx)]).tocsr()
        u, d = (a.astype(float) for a in occupations(basis, N))
        double, empty, spin = u * d, (1 - u) * (1 - d), (u - d) / 2
        above = (u + d).reshape(-1, Ly, Lx).sum(2)[:, high::2].sum(1)
        potential = diags(U * double.sum(1) + OFFSET * above).tocsr()
        H = lambda tx, ty: (potential + tx * X + ty * Y).astype(np.complex128)
        e, v = np.linalg.eigh((diags(U * double.sum(1)) + couplings(RAMP - BEFORE)[0] * X).toarray())
        weight = np.exp(-e / temperature)
        keep = weight > SMALLEST
        if not keep.any():
            continue
        states = [(v[:, keep] * np.sqrt(weight[keep])).astype(np.complex128)]
        states.append(evolve(states[0], H, np.linspace(RAMP - BEFORE, RAMP, round(BEFORE / STEP) + 1), couplings))
        cold = np.linspace(RAMP, RAMP + FREEZE, round(FREEZE / FREEZE_STEP) + 1)
        states += [evolve(states[1], H, cold, lambda t, shape=shape: couplings(t, freeze=shape)) for shape in ("linear", "exponential")]
        for k, psi in enumerate(states):
            p = twice * (abs(psi) ** 2).sum(1)
            single = lambda a: np.mean([(p @ a)[m] for m in images], 0)
            both = lambda a: np.mean([((a * p[:, None]).T @ a)[np.ix_(m, m)] for m in images], 0).ravel()
            total[k] += np.concatenate([[p.sum(), p @ double.sum(1)], single(empty), both(empty), both(spin), single(double)])
    return (up, down), total


def main(Lx, Ly, high, start, path, workers=1):
    N, temperature = Lx * Ly, start * couplings(RAMP - BEFORE)[0]
    jobs = [(Lx, Ly, high, up, atoms - up, temperature) for atoms in range(N, max(0, N - MOST_HOLES - 1), -1) for up in range((atoms + 1) // 2, atoms + 1)]
    with ProcessPoolExecutor(workers) as pool:
        keys, sums = zip(*pool.map(sector, jobs), strict=True)
    np.savez_compressed(path, keys=np.array(keys), sums=np.array(sums), stages=STAGES, Lx=Lx, Ly=Ly, high=high, start=start, temperature=temperature)
    print("written", path)


if __name__ == "__main__":
    a = sys.argv[1:]
    main(int(a[0]), int(a[1]), int(a[2]), float(a[3]), a[4], *(int(x) for x in a[5:]))
