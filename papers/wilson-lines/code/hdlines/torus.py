"""The lattice of the trapped-ion experiment, a 7 x 4 torus, and clusters of 20 sites.

The boundary condition is antiperiodic along y, which is a flux of pi through the short
direction. The initial state has a holon at (0, 0), a doublon and S^z = 0 triplets on
neighbouring sites of a snake through the lattice. Site (x, y) has the number x + Lx * y.
"""

import itertools

import numpy as np
from scipy.linalg import block_diag, expm

from . import dimers, state_vector
from .lattice import PairLines

STEPS = 4  # Trotter steps of the experiment


class Torus:
    """Cluster with the translations (Lx, shift) and (0, Ly).

    A hop across the first boundary has the phase `twist`, across the second the phase -1.
    """

    def __init__(self, Lx, Ly, shift=0, twist=1, doublon=None):
        self.Lx, self.Ly, self.shift, self.twist = Lx, Ly, shift, twist
        self.n_sites = Lx * Ly
        self.xy = [(i % Lx, i // Lx) for i in range(self.n_sites)]
        self.doublon = None if doublon is None else self.site(*doublon)
        charges = () if doublon is None else (self.site(0, 0), self.doublon)
        snake = [self.site(x, y if x % 2 == 0 else Ly - 1 - y) for x in range(Lx) for y in range(Ly)]
        spins = [i for i in snake if i not in charges]
        self.dimers = list(zip(spins[::2], spins[1::2], strict=True))

    def wrap(self, x, y):
        """Site and phase of the point (x, y)."""
        phase = 1
        while x >= self.Lx:
            x, y, phase = x - self.Lx, y - self.shift, phase * self.twist
        while x < 0:
            x, y, phase = x + self.Lx, y + self.shift, phase * np.conj(self.twist)
        return x + self.Lx * (y % self.Ly), -phase if (y // self.Ly) % 2 else phase

    def site(self, x, y):
        return self.wrap(x, y)[0]

    def hopping(self, directions=((1, 0), (0, 1))):
        """Hopping matrix with amplitude -1 for the given directions."""
        h = np.zeros((self.n_sites, self.n_sites), complex)
        for i, (x, y) in enumerate(self.xy):
            for dx, dy in directions:
                j, phase = self.wrap(x + dx, y + dy)
                h[j, i] -= phase
        return h + h.conj().T

    def bonds(self):
        """Neighbouring sites, from every site along x and then from every site along y."""
        return np.array(
            [(self.site(x, y), self.site(x + dx, y + dy)) for dx, dy in ((1, 0), (0, 1)) for x, y in self.xy]
        )

    def neighbour_pairs(self, opposite_spins=True):
        """Pairs of modes in blocks: neighbours of equal spin, the two spins of a site, neighbours of opposite spin.

        Modes 0..N-1 are the up spins, N..2N-1 the down spins, as in `lattice.constrained_pairs`.
        """
        N, B = self.n_sites, self.bonds()
        blocks = [B, B + N, np.arange(N)[:, None] + [0, N]]
        if opposite_spins:
            blocks += [B + [0, N], B + [N, 0]]
        return np.concatenate(blocks).astype(np.int32)

    def value_names(self):
        """Names of <Z> of all modes and <ZZ> of all neighbour pairs. They are the same for all boundary conditions.

        ZZ_ud_01 belongs to the two spins of the site x = 0, y = 1, and ZZ_ud_x01 to the up spin of this site and
        the down spin of its neighbour along x.
        """
        sites = [f"{x}{y}" for x, y in self.xy]
        bonds = [direction + site for direction in "xy" for site in sites]
        blocks = (("uu", bonds), ("dd", bonds), ("ud", sites), ("ud", bonds), ("du", bonds))
        return [f"Z_{spin}{site}" for spin in "ud" for site in sites] + [
            f"ZZ_{spins}_{place}" for spins, places in blocks for place in places
        ]

    def propagator(self, time):
        return expm(-1j * time * self.hopping())

    def experiment_layers(self):
        """Bonds in the order of the experiment's circuit. The hop around x comes last."""
        Lx, Ly = self.Lx, self.Ly
        columns, done, layers = list(range(Ly)), set(), []

        def add(bonds):
            new = [b for b in map(frozenset, bonds) if b not in done]
            done.update(new)
            if new:
                layers.append([tuple(b) for b in new])

        def turn():
            add(((x, c), (x + 1, c)) for x in range(Lx - 1) for c in [columns[-1] if x % 2 == 0 else columns[0]])

        turn()
        start = 0
        while len(done) < (2 * Lx - 1) * Ly:
            pairs = [(columns[p], columns[p + 1]) for p in range(start, Ly - 1, 2)]
            add(((x, a), (x, b)) for a, b in pairs if (a - b) % Ly in (1, Ly - 1) for x in range(Lx))
            for p in range(start, Ly - 1, 2):
                columns[p], columns[p + 1] = columns[p + 1], columns[p]
            turn()
            start = 1 - start
        add(((Lx - 1, c), (0, c)) for c in range(Ly))
        return layers

    def experiment_bonds(self):
        """The layers as lists of pairs of site numbers."""
        assert self.shift == 0, "the layers contain every bond only on a torus without shift"
        return [[(self.site(*a), self.site(*b)) for a, b in layer] for layer in self.experiment_layers()]

    def experiment_half_steps(self, tau):
        """Hopping before and after the interaction in one second-order Trotter step of length `tau`."""
        h, covered = self.hopping(), 0
        forward = backward = np.eye(self.n_sites, dtype=complex)
        for bonds in self.experiment_bonds():
            part = np.zeros_like(h)
            for i, j in bonds:
                part[i, j], part[j, i] = h[i, j], h[j, i]
            half, covered = expm(-0.5j * tau * part), covered + part
            forward, backward = half @ forward, backward @ half
        assert np.allclose(covered, h)
        return forward, backward

    def experiment_circuit(self, time, steps=STEPS):
        """Propagator of the experiment's circuit without interaction."""
        forward, backward = self.experiment_half_steps(time / steps)
        return np.linalg.matrix_power(backward @ forward, steps)

    def experiment_program(self, U, time, n_samples=1, seed=1, steps=STEPS):
        """Program of the state-vector code for the experiment's circuit with interaction, sampled at its end."""
        h, half_step = self.hopping(), []
        for bonds in self.experiment_bonds():
            for k in range(0, len(bonds), 2):
                sites, w = [i for bond in bonds[k : k + 2] for i in bond], np.eye(4, dtype=complex)
                for a in range(0, len(sites), 2):
                    bond = sites[a : a + 2]
                    w[a : a + 2, a : a + 2] = expm(-0.5j * time / steps * h[np.ix_(bond, bond)])
                sites += [i for i in range(self.n_sites) if i not in sites][: 4 - len(sites)]
                half_step += [state_vector.gate(spin, sites, w) for spin in (0, 1)]
        step = [*half_step, f"D {U * time / steps:.17g}", *reversed(half_step)]
        return [str(self.n_sites), *step * steps, f"S t{time:.3f} {n_samples} {seed}"]

    def occupation(self):
        """Initial density of one spin at every site."""
        n = np.full(self.n_sites, 0.5)
        if self.doublon is not None:
            n[self.site(0, 0)], n[self.doublon] = 0, 1
        return n

    def orbitals(self):
        """First and second sites of the dimers, and the sites of the unpaired up and down spin (-1 without a pair)."""
        doublon = -1 if self.doublon is None else self.doublon
        return *zip(*self.dimers, strict=True), doublon, doublon

    def sample(self, propagator, **settings):
        """Exact samples at U = 0 with the determinant sampler."""
        neighbours = [[self.site(x + dx, y + dy) for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1))] for x, y in self.xy]
        return dimers.sample(propagator, *self.orbitals(), neighbours, triplet=True, **settings)

    def exact_averages(self, propagator):
        """Exact <Z> and <ZZ> at U = 0 in the order of `value_names`."""
        return dimers.exact_averages(propagator, *self.orbitals(), self.neighbour_pairs(), triplet=True)

    def deviation(self, propagator, chains):
        """Rms deviation of sampled <Z> and <ZZ> from the exact ones at U = 0, in standard errors."""
        return dimers.deviation(chains, self.exact_averages(propagator), self.neighbour_pairs())

    def hopping_gates(self, tau):
        """exp(-i tau h) as unitaries on four sites, a list of (sites, matrix).

        Hops along y are exact. Hops along x are exact on 5 x 4 sites without shift and
        split into two sets of disjoint bonds, to second order, on the shifted clusters.
        """
        assert self.Ly == 4
        along_x, along_y = self.hopping(((1, 0),)), self.hopping(((0, 1),))

        def block(h, sites, t):
            return expm(-1j * t * h[np.ix_(sites, sites)])

        gates = []
        for x in range(self.Lx):
            column = [x + self.Lx * y for y in range(4)]
            gates.append((column, block(along_y, column, tau)))
        if self.shift == 0:
            assert self.Lx == 5
            rows = [[x + 5 * y for x in range(5)] for y in range(4)]
            return gates + state_vector.rows_of_five(block(along_x, rows[0], tau), rows)
        colors, seen = ([], []), set()
        for start in range(self.n_sites):
            ring = [start]
            while (after := self.site(ring[-1] % self.Lx + 1, ring[-1] // self.Lx)) != start:
                ring.append(after)
            if start not in seen:
                seen.update(ring)
                for n, site in enumerate(ring):
                    colors[n % 2].append([site, ring[(n + 1) % len(ring)]])
        for bonds, t in ((colors[0], tau / 2), (colors[1], tau), (colors[0], tau / 2)):
            for a, b in zip(bonds[::2], bonds[1::2], strict=True):
                gates.append((a + b, block_diag(block(along_x, a, t), block(along_x, b, t))))
        return gates

    def program(self, U, times, tau=0.1, n_samples=400000, seed=1):
        """Program of the state-vector code for the evolution at half filling, sampled at `times`."""
        return state_vector.evolution(self.n_sites, self.hopping_gates(tau), U, times, tau, n_samples, seed)

    def initial_state(self):
        return state_vector.triplet_state(self.dimers, self.doublon)

    def closed_loops(self, shapes):
        """Closed loops that fit on 5 x 5 sites of the infinite lattice, wrapped around the cluster at every position.

        Loops that meet a site of the cluster twice are left out. Returns the sites as in `closed_loops`.
        """
        found = {}
        for shape, paths in closed_loops(5, 5, shapes).items():
            x, y = paths % 5, paths // 5
            x, y = x - x.min(1, keepdims=True), y - y.min(1, keepdims=True)
            outlines = {tuple(sorted(zip(*path, strict=True))) for path in zip(x.tolist(), y.tolist(), strict=True)}
            sites = {
                tuple(sorted({self.site(x0 + a, y0 + b) for a, b in path})) for path in outlines for x0, y0 in self.xy
            }
            found[shape] = np.array(sorted(s for s in sites if len(s) == shape[0]))
        return found


def closed_loops(Lx, Ly, shapes):
    """Closed loops with the given shapes (perimeter, area) on the lattice without its periodic bonds.

    A loop is the boundary of a set of plaquettes, if this boundary is a single cycle. Returns the
    sites of the loops as one array (loops, perimeter) for every shape.
    """
    edges = [((x, y), (x + 1, y)) for x in range(Lx - 1) for y in range(Ly)]
    edges += [((x, y), (x, y + 1)) for x in range(Lx) for y in range(Ly - 1)]
    ends = np.array([[x + Lx * y for x, y in edge] for edge in edges])
    corners = [
        {(x, y), (x + 1, y), (x, y + 1), (x + 1, y + 1)} for x, y in itertools.product(range(Lx - 1), range(Ly - 1))
    ]
    touches = np.array([[set(edge) <= c for edge in edges] for c in corners], np.int8)
    chosen = (np.arange(1, 2 ** len(corners))[:, None] >> np.arange(len(corners)) & 1).astype(np.int8)
    boundary, area = chosen @ touches == 1, chosen.sum(1)
    perimeter, loops = boundary.sum(1), {}
    for p, a in shapes:
        paths = [cycle(ends[boundary[k]].tolist()) for k in np.flatnonzero((perimeter == p) & (area == a))]
        loops[p, a] = np.array([path for path in paths if path])
    return loops


def cycle(bonds):
    """Sites of the closed path that the bonds form, or None if they form something else."""
    neighbours = {}
    for a, b in bonds:
        neighbours.setdefault(a, []).append(b)
        neighbours.setdefault(b, []).append(a)
    if any(len(n) != 2 for n in neighbours.values()):
        return None
    path = list(bonds[0])
    while path[-1] != path[0]:
        a, b = neighbours[path[-1]]
        path.append(b if a == path[-2] else a)
    return path[:-1] if len(path) == len(bonds) + 1 else None


def shuffle_sites(samples, generator):
    """The same samples (samples, 2, sites) with their sites in random order. Both spins of a site move together."""
    n_samples, _, n_sites = samples.shape
    order = generator.permuted(np.tile(np.arange(n_sites), (n_samples, 1)), axis=1)
    return np.take_along_axis(samples, order[:, None], axis=2)


class TorusLines(PairLines):
    """Holon-doublon line on a cluster, averaged over all shortest paths including periodic images."""

    def __init__(self, torus, distances=(3,)):
        T, self.distances = torus, distances
        holon, doublon, distance, weight = [], [], [], []
        for i, (x0, y0) in enumerate(T.xy):
            for j, (x1, y1) in enumerate(T.xy):
                if i == j:
                    continue
                images = {
                    (x1 - x0 + a * T.Lx, y1 - y0 + a * T.shift + b * T.Ly) for a in (-1, 0, 1) for b in range(-3, 4)
                }
                M = min(abs(dx) + abs(dy) for dx, dy in images)
                if M not in distances:
                    continue
                w, n_paths = np.zeros((T.n_sites, T.n_sites)), 0
                for dx, dy in images:
                    if abs(dx) + abs(dy) > M:
                        continue
                    for steps_along_x in itertools.combinations(range(M), abs(dx)):
                        x, y, here = x0, y0, i
                        for k in range(M):
                            if k in steps_along_x:
                                x += np.sign(dx)
                            else:
                                y += np.sign(dy)
                            there = T.site(x, y)
                            w[here, there] += 1
                            here = there
                        n_paths += 1
                holon.append(i)
                doublon.append(j)
                distance.append(M)
                weight.append(w.ravel() / n_paths)
        self.i, self.j, self.distance = map(np.array, (holon, doublon, distance))
        weight = np.array(weight)
        used = np.flatnonzero(weight.any(0))
        self.path_weight, self.u, self.v = weight[:, used].astype(np.float32), used // T.n_sites, used % T.n_sites

    def per_shot(self, samples):
        """Mean over the pairs of a shot, zero for shots without a pair, as in the published raw values."""
        line, pairs = self.sums(samples)
        return np.where(pairs > 0, line / np.maximum(pairs, 1), 0)
