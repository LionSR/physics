"""Open lattices with two holes and singlets, small enough for exact evolution with interaction.

The states are of the same kind as that of the 72-qubit experiment. The 5 x 4 lattice has the distances 3 to 7.
"""

import itertools
from collections import Counter

import numpy as np
from scipy.linalg import block_diag, expm

from . import dimers, state_vector
from .lattice import bonds

# Singlets as pairs of sites (x, y). The other two sites are empty. The first three states live on 5 x 4 sites.
SINGLETS = {
    "main": [  # holes at (1, 1) and (3, 2)
        ((0, 0), (0, 1)),
        ((0, 2), (0, 3)),
        ((1, 0), (2, 0)),
        ((1, 2), (1, 3)),
        ((2, 1), (2, 2)),
        ((2, 3), (3, 3)),
        ((3, 0), (3, 1)),
        ((4, 0), (4, 1)),
        ((4, 2), (4, 3)),
    ],
    "corners": [  # holes in two opposite corners
        ((0, 1), (0, 2)),
        ((0, 3), (1, 3)),
        ((1, 0), (1, 1)),
        ((1, 2), (2, 2)),
        ((2, 0), (2, 1)),
        ((2, 3), (3, 3)),
        ((3, 1), (3, 2)),
        ((3, 0), (4, 0)),
        ((4, 1), (4, 2)),
    ],
    "centre": [  # holes on the neighbouring sites (2, 1) and (2, 2)
        ((0, 0), (0, 1)),
        ((0, 2), (0, 3)),
        ((1, 0), (1, 1)),
        ((1, 2), (1, 3)),
        ((2, 0), (3, 0)),
        ((2, 3), (3, 3)),
        ((3, 1), (3, 2)),
        ((4, 0), (4, 1)),
        ((4, 2), (4, 3)),
    ],
    "4 x 2": [((0, 0), (0, 1)), ((1, 1), (2, 1)), ((3, 0), (3, 1))],  # for tests
}


def arrangements(Lx, Ly, holes=2):
    """All ways to put singlets on neighbouring sites of an open lattice so that `holes` sites stay empty.

    Mirror images have the same lines, so one arrangement of each kind is returned: {singlets: number of images}.
    """

    def complete(free, chosen, holes):
        if not free:
            return [chosen] if holes == 0 else []
        (x, y), rest = free[0], free[1:]
        found = complete(rest, chosen, holes - 1) if holes else []
        for partner in ((x, y + 1), (x + 1, y)):
            if partner in rest:
                found += complete([s for s in rest if s != partner], (*chosen, ((x, y), partner)), holes)
        return found

    def image(singlets, mirror_x, mirror_y):
        def move(site):
            return (Lx - 1 - site[0] if mirror_x else site[0], Ly - 1 - site[1] if mirror_y else site[1])

        return tuple(sorted(tuple(sorted(map(move, pair))) for pair in singlets))

    kinds = Counter()
    for singlets in complete(list(itertools.product(range(Lx), range(Ly))), (), holes):
        kinds[min(image(singlets, a, b) for a in (0, 1) for b in (0, 1))] += 1
    return dict(sorted(kinds.items()))


class OpenLattice:
    """Site (x, y) has the number x * Ly + y. `flux` is "0" or "pi" per plaquette.

    `singlets` is a name in SINGLETS or a list like those there.
    """

    def __init__(self, Lx, Ly, flux, singlets="main"):
        self.Lx, self.Ly, self.n_sites, self.flux = Lx, Ly, Lx * Ly, flux
        singlets = SINGLETS[singlets] if isinstance(singlets, str) else singlets
        self.singlets = [(a * Ly + b, c * Ly + d) for (a, b), (c, d) in singlets]

    def hopping(self, directions="xy"):
        """Hopping matrix with amplitude -1, times (-1)^x on the bonds along y for flux pi."""
        h = np.zeros((self.n_sites, self.n_sites))
        for i, j in bonds(self.Lx, self.Ly):
            along_y = j - i == 1
            if "xy"[along_y] in directions:
                h[i, j] = h[j, i] = -((-1) ** (i // self.Ly)) if along_y and self.flux == "pi" else -1
        return h

    def hopping_gates(self, tau):
        """exp(-i tau h) as unitaries on four sites, a list of (sites, matrix).

        Without flux the hops along x and y commute, and the product is exact. With flux it is of second order.
        """
        Lx, Ly = self.Lx, self.Ly

        def part(direction, sites, t):
            return expm(-1j * t * self.hopping(direction)[np.ix_(sites, sites)])

        def along_y(t):
            columns = [[x * Ly + y for y in range(Ly)] for x in range(Lx)]
            if Ly == 4:
                return [(column, part("y", column, t)) for column in columns]
            pairs = zip(columns[::2], columns[1::2], strict=True)
            return [(a + b, block_diag(part("y", a, t), part("y", b, t))) for a, b in pairs]

        rows = [[x * Ly + y for x in range(Lx)] for y in range(Ly)]
        along_x = [(row, part("x", row, tau)) for row in rows]
        if Lx == 5:
            along_x = state_vector.rows_of_five(along_x[0][1], rows)
        return along_y(tau) + along_x if self.flux == "0" else along_y(tau / 2) + along_x + along_y(tau / 2)

    def initial_state(self):
        """Product of the singlets, with the down spins replaced by missing down spins, see `state_vector`."""
        n, Ly = len(self.singlets), self.Ly
        state = np.zeros(2**n, state_vector.RECORD)
        for m, choice in enumerate(itertools.product((0, 1), repeat=n)):
            up = [pair[c] for pair, c in zip(self.singlets, choice, strict=True)]
            down = [pair[1 - c] for pair, c in zip(self.singlets, choice, strict=True)]
            missing = [i for i in range(self.n_sites) if i not in down]
            sign = state_vector.permutation_sign(up) * state_vector.permutation_sign(down)
            sign *= (-1) ** sum(i + i // Ly + i % Ly for i in missing)
            state[m] = sum(1 << i for i in up), sum(1 << i for i in missing), sign * 2 ** (-n / 2), 0
        return state

    def evolve(self, U, times, tau, seed, n_samples=400000, threads=4):
        """Independent samples of the exact evolution as {time: array (samples, 2, sites)}."""
        gates = self.hopping_gates(tau)
        program = state_vector.evolution(self.n_sites, gates, -U, times, tau, n_samples, seed)
        samples, _ = state_vector.run(program, self.initial_state(), threads)
        return {t: state_vector.undo_particle_hole(samples[f"t{t:.3f}"]) for t in times}

    def sample_free(self, time, **settings):
        """Samples at U = 0 from the determinant sampler, as an array (chains, samples, 2, sites)."""
        first, second = zip(*self.singlets, strict=True)
        neighbours = dimers.open_lattice_neighbours(self.Lx, self.Ly)
        return dimers.sample(expm(-1j * time * self.hopping()), first, second, -1, -1, neighbours, **settings)

    def deviation(self, time, chains, pairs):
        """Rms deviation of sampled <Z> and <ZZ> from the exact ones at U = 0, in standard errors."""
        first, second = zip(*self.singlets, strict=True)
        exact = dimers.exact_averages(expm(-1j * time * self.hopping()), first, second, -1, -1, pairs)
        return dimers.deviation(chains, exact, pairs)
