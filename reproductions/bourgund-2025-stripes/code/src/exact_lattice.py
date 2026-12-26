"""Exact hole correlations and energies on open 4 x 4 sites for the two Hamiltonians of the tensor network: exact_4x4.csv.

usage: exact_lattice.py output.csv [vectors] [workers]

Energies are in units of t_x, with U = 27, an offset of 0.65 U, and the t_y that gives J_y = 0.6 in second order.
  exchange  J_y (S_i S_j - n_i n_j / 4) between neighbouring chains and no potential
  hopping   the exact terms of columns.py. The higher chains get the potential W, the lower ones -W, in addition to the energy that an atom next to an empty site
            gains, summed over its two neighbours. W = -0.045 gives both kinds of chains the same density on 12 x 12 sites.
Both have the hopping along the chains with its second order in t_x / U, because the network keeps the doubly occupied sites along the chains.
Thermal averages use random vectors, sectors with up to 3000 configurations the exact trace. At most nine sites are empty.
The correlations are defined as in images.py, with the offset subtracted, for perfect images. "energy" is the mean energy per site without the chemical potential,
and "energy along" the part that belongs to the motion along the chains. Errors: standard error over the random vectors.
"""
import csv
import itertools
import sys
from concurrent.futures import ProcessPoolExecutor
from math import comb

import numpy as np
from quspin.tools.evolution import expm_multiply_parallel

from columns import across, along, column, exchange, strings
from images import SMALL, pairs
from preparation import configurations, matrix

L, HIGH, W, MOST_HOLES, EXACT = 4, 0, -0.045, 9, 3000
U, OFFSET, EXCHANGE = 27.0, 0.65 * 27.0, 0.6
TY = (EXCHANGE * (U**2 - OFFSET**2) / (4 * U)) ** 0.5
BETAS, POTENTIALS = (2.5, 3.0), (0.75, 1.05)


def chain_terms(Lx, Ly):
    """The hopping along the chains with its second order, in units of t_x."""
    first, second = along(Lx, Ly)
    return [*first, *([name, [[c[0] / U, *c[1:]] for c in part]] for name, part in second)]


def hamiltonian_terms(model):
    """The terms along the chains, and the others."""
    chains = chain_terms(L, L)
    if model == "exchange":
        return chains, exchange(L, L, EXCHANGE)
    terms = {(n, a): strings(column(n, a, TY, U, OFFSET), n) for n in (2, 3) for a in (0, 1)}
    shift = column(2, 0, TY, U, OFFSET)[(1, 0), (1, 0)]          # energy of an atom on the higher site next to an empty one
    level = [[(1 if y % 2 == HIGH else -1) * (W - 2 * shift), y * L + x] for y in range(L) for x in range(L)]
    return chains, [*across(L, L, HIGH, terms), ["n|", level], ["|n", level]]


def sector(job):
    """Weight, energies, empty sites and their products for every random vector and temperature, without the chemical potential."""
    up, down, vectors, (chains, others) = job
    basis, empty, _, _ = configurations(L, L, HIGH, up, down)
    X = sum(matrix(basis, [t]) for t in chains)
    H = X + sum(matrix(basis, [t]) for t in others)
    if basis.Ns <= EXACT:
        e, v = np.linalg.eigh(H.toarray())
        moving = (v * (X @ v)).sum(0)
        weights = [[((v**2) @ w, w @ e, w @ moving) for w in (np.exp(-b * e) for b in BETAS)]] * vectors
    else:
        rng, weights = np.random.default_rng([up, down]), []
        for _ in range(vectors):
            psi, row = rng.standard_normal(basis.Ns), []
            for b, last in zip(BETAS, (0, *BETAS), strict=False):
                psi = expm_multiply_parallel(H, a=-(b - last) / 2).dot(psi)
                row.append((psi**2, psi @ (H @ psi), psi @ (X @ psi)))
            weights.append(row)
    table = [[np.concatenate([[w.sum()], w @ empty, ((empty * w[:, None]).T @ empty).ravel(), energies]) for w, *energies in row] for row in weights]
    return up + down, 1 if up == down else 2, np.array(table)


def correlations(sums, b, mu, vector):
    N, beta = L * L, BETAS[b]
    top = max(beta * mu * n for n, *_ in sums)
    total = sum(np.exp(beta * mu * n - top) * twice * part[vector, b] for n, twice, part in sums)
    mean, both = total[1:N + 1] / total[0], (total[N + 1:-2] / total[0]).reshape(N, N)
    number = mean.sum()
    offset = (both.sum() - number**2 - number * (1 - number / N)) / number**2
    g = [both[i, j].sum() / (mean[i] * mean[j]).sum() - 1 - offset for i, j in (pairs(k, L, 0) for k in SMALL)]
    return np.array([number / N, offset, *g, *(total[-2:] / total[0] / N)])


def main(path, vectors=8, workers=1):
    N, numbers = L * L, [(up, atoms - up) for atoms in range(L * L - MOST_HOLES, L * L + 1) for up in range((atoms + 1) // 2, atoms + 1)]
    numbers.sort(key=lambda s: -comb(N, s[0]) * comb(N - s[0], s[1]))
    with open(path, "w", newline="", encoding="utf-8") as f, ProcessPoolExecutor(workers) as pool:
        out = csv.writer(f, lineterminator="\n")
        columns = ["doping", "offset", *SMALL, "energy", "energy along"]
        out.writerow(["model", "beta", "mu", *columns, *(f"{c} error" for c in columns)])
        for model in ("exchange", "hopping"):
            terms = hamiltonian_terms(model)
            sums = list(pool.map(sector, [(*s, vectors, terms) for s in numbers]))
            for (b, beta), mu in itertools.product(enumerate(BETAS), POTENTIALS):
                values = np.array([correlations(sums, b, mu, v) for v in range(vectors)])
                out.writerow([model, f"{beta:g}", f"{mu:g}", *(f"{v:.5f}" for v in (*values.mean(0), *values.std(0, ddof=1) / vectors**0.5))])
    print("written", path)


if __name__ == "__main__":
    main(sys.argv[1], *(int(a) for a in sys.argv[2:]))
