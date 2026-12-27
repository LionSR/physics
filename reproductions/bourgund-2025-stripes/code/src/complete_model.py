"""Thermal hole correlations of the complete Hubbard model with the offset, against the Hamiltonian of columns.py, on up to nine sites.

usage: complete_model.py output.csv [2x3_0 2x3_1 2x4_0 3x3_0 3x3_1]

A lattice is Lx x Ly _ high. Energies are in units of t_x, with the parameters of exact_lattice.py.

The complete model has t_x, t_y, U and the offset, and doubly occupied sites. The number of atoms in the higher chains is conserved up to virtual processes, so
its thermal state contains only the eigenstates that belong to configurations without doubly occupied sites and with a fixed number of atoms in the higher
chains. They are rotated onto these configurations, which corresponds to a slow freezing of the lattice. In "virtual pairs visible" the same states are not
rotated, as after a sudden freezing, with the same chemical potentials. This tests virtual_pairs.py. Three Hamiltonians without doubly occupied sites:
  exchange      only the exchange between the chains
  second order  all terms of the second order in t_y
  exact terms   the terms of columns.py, as in the tensor network
Along the chains all three contain the second order in t_x / U. The higher and the lower chains have the same density of empty sites, 14%. The correlations are
g(d) - 1 = sum <h_i h_j> / sum <h_i><h_j> - 1 without an offset.
"""
import csv
import itertools
import sys

import numpy as np
from quspin.basis import spinful_fermion_basis_general
from scipy.optimize import root
from scipy.sparse import diags
from scipy.sparse.csgraph import connected_components

from columns import hop, occupations, rotated, site_pairs
from exact_lattice import OFFSET, TY, U

DENSITY, BETAS, MOST_HOLES = 0.14, (2.5, 3.0), 6
DISTANCES = ["0,1", "0,2", "1,1", "1,0", "2,0"]
VISIBLE = "complete, virtual pairs visible"


def reflections(Lx, Ly):
    """The sites after every reflection of the lattice. The one across the chains exchanges higher and lower chains if Ly is even."""
    site = np.arange(Lx * Ly).reshape(Ly, Lx)
    out = [site, site[:, ::-1]]
    return [s.ravel() for s in out + ([s[::-1] for s in out] if Ly % 2 else [])]


def blocks(Lx, Ly, up, down):
    """One basis for every behaviour under the reflections. A symmetric state is stored by one configuration, so averages have to run over the reflections."""
    images = reflections(Lx, Ly)
    maps = {"xblock": images[1]} | ({"yblock": images[2]} if Ly % 2 else {})
    for signs in itertools.product((0, 1), repeat=len(maps)):
        basis = spinful_fermion_basis_general(Lx * Ly, Nf=(up, down), **{k: (m, s) for (k, m), s in zip(maps.items(), signs, strict=True)})
        if basis.Ns:
            yield basis


def record(results, name, up, down, k, empty, probabilities):
    twice = 1 if up == down else 2
    for b, p in enumerate(probabilities):
        results.setdefault(name, [[], []])[b].append((up + down - k, k, twice * p.sum(), twice * p @ empty, twice * (empty * p[:, None]).T @ empty))


def sector(Lx, Ly, high, up, down, results):
    N = Lx * Ly
    along = [(y * Lx + x, y * Lx + x + 1) for y in range(Ly) for x in range(Lx - 1)]
    bond = lambda y: [(y * Lx + x, (y + 1) * Lx + x) for x in range(Lx)]
    count = lambda u, d: ((u + d).astype(int), (u * d).sum(1).astype(int), (u + d).reshape(-1, Ly, Lx).sum(2)[:, high::2].sum(1).astype(int))
    for basis in blocks(Lx, Ly, up, down):          # the complete model
        n, doubles, above = count(*occupations(basis, N))
        H = (hop(basis, 1.0, along) + hop(basis, TY, [b for y in range(Ly - 1) for b in bond(y)])).toarray() + np.diag(U * doubles + OFFSET * above)
        e, v = np.linalg.eigh(H)
        for k in np.unique(above[doubles == 0]):
            P = np.flatnonzero((doubles == 0) & (above == k))
            chosen = np.sort(np.argsort(-(v[P] ** 2).sum(0))[:len(P)])
            left, _, right = np.linalg.svd(v[np.ix_(P, chosen)])
            weights = [np.exp(-b * (e[chosen] - OFFSET * k)) for b in BETAS]
            record(results, "complete", up, down, k, (n[P] == 0).astype(float), [(left @ right) ** 2 @ w for w in weights])
            record(results, VISIBLE, up, down, k, (n == 0).astype(float), [v[:, chosen] ** 2 @ w for w in weights])
    # the Hamiltonians without doubly occupied sites
    basis = spinful_fermion_basis_general(N, Nf=(up, down))
    n, doubles, above = count(*occupations(basis, N))
    potential, X = U * doubles + OFFSET * above, hop(basis, 1.0, along).tocsr()
    Y = [hop(basis, TY, bond(y)).tocsr() for y in range(Ly - 1)]
    for k in np.unique(above[doubles == 0]):
        P = np.flatnonzero((doubles == 0) & (above == k))
        first = (X[P][:, P] - X[:, P].T @ X[:, P].multiply((doubles == 1)[:, None] / U)).toarray()
        # states that the hopping across the chains reaches from P; the third-neighbour columns couple only through them
        V = sum(Y)[:, P]
        gap = np.where((doubles > 1) | (above == k), np.inf, potential - OFFSET * k)
        second = {d: -(V.T @ V.multiply(((doubles == d) / gap)[:, None])).toarray() for d in (0, 1)}
        same = (n[P][:, None] == n[P][None]).all(-1)
        three = sum(block(Y[y] + Y[y + 1], potential, P, OFFSET * k, n) for y in range(Ly - 2)) - sum(block(Y[y], potential, P, OFFSET * k, n) for y in range(1, Ly - 2))
        for name, H in (("exchange", second[1] * same), ("second order", second[0] + second[1]), ("exact terms", three)):
            e, v = np.linalg.eigh(first + H)
            record(results, name, up, down, k, (n[P] == 0).astype(float), [v**2 @ np.exp(-b * e) for b in BETAS])


def block(hopping, potential, P, energy, n):
    """rotated() for a Hamiltonian that keeps the atoms of every column: solved in the connected parts of the configurations."""
    H = hopping + diags(potential)
    label = connected_components(H)[1]
    out = np.zeros((len(P), len(P)))
    for c in np.unique(label[P]):
        mine, members = np.flatnonzero(label[P] == c), np.flatnonzero(label == c)
        out[np.ix_(mine, mine)] = rotated(H[members][:, members].toarray(), np.searchsorted(members, P[mine]), energy)
    return out


def average(parts, mu, beta):
    """Empty sites and their products for the chemical potentials mu = (lower chains, higher chains)."""
    exponent = np.array([beta * (mu[0] * low + mu[1] * high) for low, high, *_ in parts])
    w = np.exp(exponent - exponent.max())
    Z = sum(x * part[2] for x, part in zip(w, parts, strict=True))
    return tuple(sum(x * part[k] for x, part in zip(w, parts, strict=True)) / Z for k in (3, 4))


def table(Lx, Ly, high):
    N, results = Lx * Ly, {}
    for atoms in range(max(1, N - MOST_HOLES), N + 1):
        for up in range((atoms + 1) // 2, atoms + 1):
            sector(Lx, Ly, high, up, atoms - up, results)
    images, higher = reflections(Lx, Ly), (np.arange(N) // Lx) % 2 == high
    for (b, beta), (name, by_beta) in itertools.product(enumerate(BETAS), results.items()):
        density = lambda mu: (lambda h: np.array([h[~higher].mean(), h[higher].mean()]))(np.mean([average(by_beta[b], mu, beta)[0][m] for m in images], 0))
        if name != VISIBLE:          # comes directly after "complete" and has the same chemical potentials
            mu = root(lambda mu: np.log(density(mu) / DENSITY), [0.8, 0.8], tol=1e-10).x
            assert abs(density(mu) - DENSITY).max() < 1e-6
        h, both = average(by_beta[b], mu, beta)
        h, both = np.mean([h[m] for m in images], 0), np.mean([both[np.ix_(m, m)] for m in images], 0)
        g = []
        for dx, dy in (map(int, d.split(",")) for d in DISTANCES):
            ij = site_pairs(Lx, Ly, dx, dy)
            g.append(f"{sum(both[i, j] for i, j in ij) / sum(h[i] * h[j] for i, j in ij) - 1:.4f}" if ij else "")
        yield [f"{Lx} x {Ly}", high, f"{beta:g}", name, *g]


def main(path, *lattices):
    with open(path, "w", newline="", encoding="utf-8") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(["lattice", "high", "beta", "model", *DISTANCES])
        for lattice in lattices or ("2x3_0", "2x3_1", "2x4_0", "3x3_0", "3x3_1"):
            for row in table(*(int(a) for a in lattice.replace("_", "x").split("x"))):
                out.writerow(row)
                print(*row, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
