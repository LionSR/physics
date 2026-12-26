"""Two sites, two links and two static charges, the minimal model of arXiv:2612.15713, with links up to any spin.

A gauge transformation sets the lower link to one. What remains is one link, two sites with two colors of fermions and two
static charges, all of them in a singlet. The electric field of the lower link is the sum of the other charges at site 1.
Spins are integers here: `largest` is twice the largest spin of a link. All matrices act on the gauge-invariant states with
two fermions.
"""
from functools import cache, reduce

import numpy as np
import scipy.sparse as sp
from scipy.optimize import brentq
from scipy.sparse.csgraph import connected_components


def spin(size):
    """Matrices of the three components of a spin with `size` states, from the highest weight down."""
    j = (size - 1) / 2
    m = j - np.arange(size)
    up = np.diag(np.sqrt(j * (j + 1) - m[1:] * (m[1:] + 1)), 1)
    return [(up + up.T) / 2, (up - up.T) / 2j, np.diag(m).astype(complex)]


def clebsch(size, k, a, new):
    """Coefficient of spin 1/2 (state `a`) with a spin of `size` states (state `k`) in the product with `new` states."""
    j, s = (size - 1) / 2, 0.5 - a
    total = j - k + s
    if new == size + 1:
        return np.sqrt((j + 2 * s * total + 0.5) / (2 * j + 1))
    return -2 * s * np.sqrt(max(j - 2 * s * total + 0.5, 0) / (2 * j + 1))


def link(largest):
    """Parallel transporter U[a][b], left and right generators and squared electric field on the states |j, m, n>."""
    labels = [(size, k, n) for size in range(1, largest + 2) for k in range(size) for n in range(size)]
    index = {label: i for i, label in enumerate(labels)}
    U = np.zeros((2, 2, len(labels), len(labels)))
    for (size, k, n), i in index.items():
        for new in (size - 1, size + 1):
            for a in range(2):
                for b in range(2):
                    shift = (new - size) / 2 - 0.5
                    target = index.get((new, round(k + a + shift), round(n + b + shift)))
                    if target is not None:
                        U[a, b, target, i] = np.sqrt(size / new) * clebsch(size, k, a, new) * clebsch(size, n, b, new)
    left, right = np.zeros((2, 3, len(labels), len(labels)), complex)
    for size in range(1, largest + 2):
        block = [index[size, k, n] for k in range(size) for n in range(size)]
        for v, S in enumerate(spin(size)):
            left[v][np.ix_(block, block)] = np.kron(-S.T, np.eye(size))
            right[v][np.ix_(block, block)] = np.kron(np.eye(size), S)
    return U, left, right, np.array([(size**2 - 1) / 4 for size, _, _ in labels])


def kron(*factors):
    return sp.csr_array(reduce(lambda x, y: sp.kron(x, y, format="csr"), factors))


class Model:
    """Matrices of the hopping, the electric energy, the trace of the plaquette and the fermion numbers."""

    def __init__(self, largest):
        U, left, right, field = link(largest)
        S, colors, eye = spin(2), range(2), sp.identity
        parity, lower = np.diag([1.0, -1]), np.array([[0.0, 1], [0, 0]])
        f = [kron(*[parity] * k, lower, *[np.eye(2)] * (3 - k)) for k in range(4)]  # two colors of site 0, then of site 1
        # Order of the factors: the link, four fermion modes (16 states), two static charges (4 states)
        on_link = lambda A: kron(A, eye(64))
        on_sites = lambda A: kron(eye(len(field)), A, eye(4))
        static = lambda x, A: kron(eye(16 * len(field)), *((A, np.eye(2)) if x == 0 else (np.eye(2), A)))
        charge = lambda x, v: sum(S[v][a, b] * (f[2 * x + a].T @ f[2 * x + b]) for a in colors for b in colors)
        lower_field = [on_link(right[v]) + on_sites(charge(1, v)) + static(1, S[v]) for v in range(3)]
        total = [lower_field[v] + on_link(left[v]) + on_sites(charge(0, v)) + static(0, S[v]) for v in range(3)]
        number = [sum(f[2 * x + a].T @ f[2 * x + a] for a in colors) for x in range(2)]

        two = abs(on_sites(number[0] + number[1]).diagonal() - 2) < 1e-9
        sector = np.flatnonzero(two & (abs(total[2].diagonal()) < 1e-9))
        cut = lambda A: sp.csr_array(A)[sector][:, sector].toarray()
        values, singlets = np.linalg.eigh(cut(sum(g @ g for g in total)))
        singlets = singlets[:, values < 1e-6]
        lower_square = sum(e @ e for e in lower_field)
        values, rotation = np.linalg.eigh(singlets.conj().T @ cut(lower_square) @ singlets)
        basis = singlets @ rotation[:, values < largest / 2 * (largest / 2 + 1) + 1e-6]

        def project(A):
            A = basis.conj().T @ cut(A) @ basis
            return (A + A.conj().T) / 2

        upper = sum(kron(U[a, b], f[a].T @ f[2 + b], eye(4)) for a in colors for b in colors)
        below = on_sites(sum(f[2 + a].T @ f[a] for a in colors))
        # The sum with its conjugate is twice the Hermitian part. The sign is the staggered phase of the plaquette.
        self.hopping = project(upper) - project(below)
        self.electric = project(on_link(np.diag(field))) + project(lower_square)
        self.trace = project(on_link(U[0, 0] + U[1, 1]))
        self.difference = project(on_sites(number[0] - number[1]))
        self.single = sum(project(on_sites(n @ (2 * eye(16) - n))) for n in number) / 2
        self.size = len(self.trace)
        self.sectors = self._sectors()

    def _sectors(self):
        """Bases of the sectors of the broken string ("odd"), of the symmetric intact string ("even") and of all others.

        Odd and even refer to the reflection that exchanges the links. The eigenstates of a sum of the terms with generic
        factors belong to one sector each, and no term connects states of different sectors. There are more than two sectors,
        because the model has a further symmetry, which exchanges the sites together with particles and holes.
        """
        terms = (self.hopping, self.electric, self.trace, self.difference)
        states = np.linalg.eigh(sum(x * A for x, A in zip((0.61, 0.37, 1.13, 0.29), terms)))[1]
        linked = sum(abs(states.conj().T @ A @ states) for A in terms) > 1e-8
        label = connected_components(sp.csr_array(linked))[1]
        strings = {
            "odd": self.electric + self.difference @ self.difference,
            "even": self.electric + 10 * self.difference - 0.1 * self.trace,
        }
        sectors, rest = {}, np.ones(self.size, bool)
        for name, energy in strings.items():
            weight = np.bincount(label, abs(states.conj().T @ np.linalg.eigh(energy)[1][:, 0]) ** 2)
            member = label == np.argmax(weight)
            if max(weight) < 1 - 1e-8 or not all(rest[member]):
                raise RuntimeError(f"weights of the {name} string in the sectors: {weight}")
            sectors[name] = states[:, member]
            rest &= ~member
        return sectors | ({"other": states[:, rest]} if any(rest) else {})

    @cache
    def _terms(self, sector):
        P = self.sectors[sector]
        return [P.conj().T @ A @ P for A in (self.hopping, self.electric, self.trace, self.difference, self.single)]

    def lowest(self, g, m, sector):
        """Energy and expectation values of the lowest state of a sector."""
        hopping, electric, trace, difference, single = self._terms(sector)
        values, vectors = np.linalg.eigh(hopping + g**2 / 2 * electric - 2 / g**2 * trace + m * difference)
        mean = lambda A: float((vectors[:, 0].conj() @ A @ vectors[:, 0]).real)
        return {
            "energy": float(values[0]),
            "hopping": mean(hopping),
            "density": 1 + mean(difference) / 2,
            "plaquette": mean(trace) / 2,
            "magnetic": -2 / g**2 * mean(trace),
            "mesons": mean(single),
        }

    def ground(self, g, m):
        """The lowest state of all sectors, with the name of its sector."""
        states = {s: self.lowest(g, m, s) for s in self.sectors}
        best = min(states, key=lambda s: states[s]["energy"])
        return states[best] | {"sector": best}

    def crossing(self, g, most=40.0):
        """Mass above zero at which the lowest levels of the two sectors cross, or None."""
        gap = lambda m: self.lowest(g, m, "even")["energy"] - self.lowest(g, m, "odd")["energy"]
        return brentq(gap, 0, most, xtol=1e-12) if gap(0) > 0 > gap(most) else None

    def breaking(self, g, most=40.0):
        """Mass at which the density of particles of the ground state is one half."""
        return brentq(lambda m: self.ground(g, m)["density"] - 0.5, 0, most, xtol=1e-10)
