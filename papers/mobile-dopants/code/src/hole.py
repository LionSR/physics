"""One mobile hole in a lattice of spins: Hamiltonian, thermal weights and correlation functions.

The model is the t-t' Hubbard model at large U, projected on states without doublons and expanded to second order in the hopping:

    H = P (T - T Q T / U) P,    T = sum_ij h_ij c_i^+ c_j,    h_ij = -t between nearest neighbours and -t' along both diagonals.

P removes all states with a doublon, and Q projects on states with one doublon. The second term contains the exchange, its diagonal
part and hops over two sites. A basis state is the position of the hole and one spin per remaining site. All observables are diagonal.
"""
from itertools import product
from math import comb

import numpy as np
from quspin.basis import spinful_fermion_basis_general
from quspin.operators import hamiltonian
from scipy.special import ive

U = 11.2
BETAS = np.array([2.0, 3.0, 4.0])  # inverse temperatures in units of 1/t
SUPERCELLS = {12: ((2, -2), (3, 3)), 16: ((4, 0), (0, 4)), 20: ((4, 2), (-2, 4)), 64: ((8, 0), (0, 8)), 144: ((12, 0), (0, 12))}
CLUSTERS = {
    "cross": [r for r in product(range(-1, 2), repeat=2) if abs(r[0]) + abs(r[1]) <= 1],
    "square": [r for r in product(range(-1, 2), repeat=2)],
    "diamond": [r for r in product(range(-2, 3), repeat=2) if abs(r[0]) + abs(r[1]) <= 2],
}
POINT_GROUP = [np.array(g) for g in ([[1, 0], [0, 1]], [[0, -1], [1, 0]], [[-1, 0], [0, -1]], [[0, 1], [-1, 0]],
                                     [[1, 0], [0, -1]], [[-1, 0], [0, 1]], [[0, 1], [1, 0]], [[0, -1], [-1, 0]])]


class Torus:
    """Periodic lattice with the sites of one supercell. Site 0 is the origin."""

    def __init__(self, sites):
        self.cell = np.array(SUPERCELLS[sites]).T
        self.size = sites
        found = {}
        for r in sorted(product(range(-6, 7), repeat=2), key=lambda r: (abs(r[0]) + abs(r[1]), r)):
            found.setdefault(self._key(r), r)
        self.index = {key: k for k, key in enumerate(found)}
        self.positions = list(found.values())
        assert len(self.positions) == sites and self.positions[0] == (0, 0)

    def _key(self, r):
        a = np.linalg.solve(self.cell, np.array(r, float))
        return tuple(int(round(x * self.size)) % self.size for x in a)

    def site(self, r):
        return self.index[self._key(r)]

    def translate(self, d):
        """Site reached from every site by the displacement d."""
        return np.array([self.site((x + d[0], y + d[1])) for x, y in self.positions])

    def hopping(self, tprime, boundary=(1, 1)):
        """Hopping matrix. `boundary` holds the signs of hops across the two borders of the supercell, -1 for an antiperiodic one."""
        h, r = np.zeros((self.size, self.size)), np.array(self.positions)
        for d, t in (((1, 0), 1.0), ((0, 1), 1.0), ((1, 1), tprime), ((1, -1), tprime)):
            for step in (np.array(d), -np.array(d)):
                target = self.translate(step)
                crossings = np.rint(np.linalg.solve(self.cell, (r + step - r[target]).T)).astype(int)
                signs = np.where(crossings % 2, np.array(boundary)[:, None], 1).prod(axis=0)
                np.add.at(h, (target, np.arange(self.size)), -t * signs)
        return h


def open_hopping(sites, tprime):
    """Hopping matrix of an open set of lattice sites."""
    amplitude = {(1, 0): -1.0, (0, 1): -1.0, (1, 1): -tprime}
    return np.array([[amplitude.get((abs(a[0] - b[0]), abs(a[1] - b[1])), 0.0) for b in sites] for a in sites])


def cluster_hopping(shape, tprime):
    """Hopping matrix of an open cluster and the index of its centre."""
    sites = CLUSTERS[shape]
    return open_hopping(sites, tprime), sites.index((0, 0))


def hole_states(size):
    """Codes and occupations (down, up) of all spin states with the hole at site 0. Bit i of a code is set for spin up at site i."""
    codes = np.arange(0, 1 << size, 2)
    up = ((codes[:, None] >> np.arange(size)) & 1).astype(np.int8)
    down = 1 - up
    down[:, 0] = 0
    return codes, down, up


def basis(sites, down, holes=1):
    """All states with the given numbers of holes and of spins down. QuSpin stores spin up first."""
    up = sites - holes - down
    states = comb(sites, down + up) * comb(down + up, down)
    return spinful_fermion_basis_general(sites, Nf=(up, down), double_occupancy=False, Ns_block_est=states + 100)


def occupations(b):
    """Occupations (down, up) of every basis state."""
    states = np.asarray(b.states).astype(np.uint64)
    bits = [((states >> np.uint64(k)) & np.uint64(1)).astype(np.int8) for k in range(int(b.N) - 1, -1, -1)]
    up, down = np.split(np.stack(bits, axis=1), 2, axis=1)
    return down, up


def hamiltonian_parts(h, b):
    """Sparse matrices of the direct hops, of the exchange with its diagonal part, and of the hops over two sites."""
    n = len(h)
    near = [[i for i in range(n) if i != j and abs(h[i, j]) > 1e-12] for j in range(n)]
    links = [[h[i, j], i, j] for j in range(n) for i in near[j]]
    density, density2, flip, flip2, same_up, same_down, cross_up, cross_down = ([] for _ in range(8))
    for j in range(n):
        for i in near[j]:
            for k in near[j]:
                w = -h[k, j] * h[j, i] / U  # a particle visits site j, which holds the opposite spin
                if k == i:
                    density.append([w, i, j]), density2.append([w, j, i])
                    flip.append([w, i, j, j, i]), flip2.append([w, j, i, i, j])
                else:
                    same_up.append([w, k, i, j]), same_down.append([w, j, k, i])
                    cross_up.append([w, k, j, j, i]), cross_down.append([w, j, i, k, j])
    groups = (
        [["+-|", links], ["|+-", links]],
        [["n|n", density], ["n|n", density2], ["+-|+-", flip], ["+-|+-", flip2]],
        [["+-|n", same_up], ["n|+-", same_down], ["+-|+-", cross_up], ["+-|+-", cross_down]],
    )
    checks = dict(check_symm=False, check_herm=False, check_pcon=False)
    return [sum(hamiltonian([term], [], basis=b, dtype=np.float64, **checks).tocsr() for term in g) for g in groups]


def spectral_bounds(H):
    """Bounds of the spectrum from 60 Lanczos steps, with a margin."""
    v = np.random.default_rng(1).normal(size=H.shape[0])
    v /= np.linalg.norm(v)
    old, b, diagonal, off = 0 * v, 0.0, [], []
    for _ in range(60):
        w = H @ v - b * old
        a = v @ w
        w -= a * v
        b = np.linalg.norm(w)
        diagonal.append(a), off.append(b)
        old, v = v, w / b
    e = np.linalg.eigvalsh(np.diag(diagonal) + np.diag(off[:-1], 1) + np.diag(off[:-1], -1))
    return e[0] - 0.05, e[-1] + 0.05


def half_evolution(H, first, bounds, mask=1.0):
    """exp(-beta (H - low) / 2) on the columns of `first` for all BETAS, by Chebyshev polynomials.

    With a mask of zeros and ones the operator is mask H mask, which confines every column to its own part of the space.
    """
    low, high = bounds
    half, centre = (high - low) / 2, (high + low) / 2
    x = BETAS.max() / 2 * half
    count = int(8 + 1.3 * x + 6 * np.sqrt(x))
    coefficients = np.array([(2 - (k == 0)) * (-1) ** k * ive(k, BETAS / 2 * half) for k in range(count)])

    def apply(v):
        return mask * ((H @ v - centre * v) / half)

    old, new = first, apply(first)
    out = [c0 * old + c1 * new for c0, c1 in zip(*coefficients[:2])]
    for k in range(2, count):
        old, new = new, 2 * apply(new) - old
        for b in range(len(BETAS)):
            out[b] += coefficients[k][b] * new
    return out


def observables(torus, down, up):
    """Diagonal observables [observable, state], averaged over all translations and the eight point operations.

    Order: C(1,0), C(1,1), number of holes, and the products n_hole m m for the square bond, the diamond bond and across the hole.
    """
    m = (up - down).astype(np.int16)
    hole = (1 - up) * (1 - down)
    translated = {}

    def shift(g, r):
        d = tuple(int(x) for x in g @ np.array(r))
        if d not in translated:
            translated[d] = torus.translate(d)
        return translated[d]

    def mean(weight, a, b):
        return np.mean([(weight * m[:, shift(g, a)] * m[:, shift(g, b)]).mean(axis=1) for g in POINT_GROUP], axis=0)

    return np.array([mean(1, (0, 0), (1, 0)), mean(1, (0, 0), (1, 1)), hole.mean(axis=1),
                     mean(hole, (1, 0), (1, 1)), mean(hole, (1, 0), (0, 1)), mean(hole, (1, 0), (-1, 0))])


NAMES = ["C2(1)", "C2(sqrt2)", "square bond", "diamond bond", "across"]


def connected(averages):
    """C2(1), C2(sqrt2) and, next to the hole, the square and diamond bonds minus their mean over the lattice, and the pair across the hole."""
    near, diagonal, n, square, diamond, across = averages
    return np.array([near, diagonal, square / n - near, diamond / n - diagonal, across / n])
