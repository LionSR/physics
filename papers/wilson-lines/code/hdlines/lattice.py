"""Open L x L or Lx x Ly lattice: bonds, constrained pairs, shortest paths and the holon-doublon line.

Site (x, y) has the number x * Ly + y.
"""

import itertools
from math import comb

import numpy as np

# Number of up and down spins for the initial states with two holes.
PARTICLES = {4: (7, 7), 5: (12, 11), 6: (17, 17)}

ALL_TIMES = tuple(round(0.25 + 0.05 * k, 2) for k in range(20))
EARLY = tuple(t for t in ALL_TIMES if t <= 0.5)
LATE = tuple(t for t in ALL_TIMES if t >= 0.55)
LATEST = (1.0, 1.05, 1.1, 1.15, 1.2)


def bonds(Lx, Ly=None):
    """Neighbouring sites, first the pairs along x, then those along y. The lattice is square without `Ly`."""
    Ly = Ly or Lx
    along_x = [(x * Ly + y, (x + 1) * Ly + y) for x in range(Lx - 1) for y in range(Ly)]
    along_y = [(x * Ly + y, x * Ly + y + 1) for x in range(Lx) for y in range(Ly - 1)]
    return along_x + along_y


def constrained_pairs(Lx, opposite_spins=False, Ly=None):
    """Pairs of modes whose <ZZ> is fixed. Modes 0..N-1 are up spins, N..2N-1 down spins.

    The first block is the choice of the 72-qubit experiment: neighbours of equal
    spin and the two spins of each site. `opposite_spins` adds the neighbours of
    opposite spin.
    """
    N, B = Lx * (Ly or Lx), bonds(Lx, Ly)
    pairs = [(i, j) for i, j in B] + [(i + N, j + N) for i, j in B] + [(i, i + N) for i in range(N)]
    if opposite_spins:
        pairs += [(i, j + N) for i, j in B] + [(i + N, j) for i, j in B]
    return np.array(pairs, np.int32)


def value_names(Lx, Ly=None, pairs=None):
    """Names of the local values: Z of every mode and ZZ of every pair, for example ZZ_u00_d01.

    u and d are the spins, followed by x and y. Without `pairs` they are those of all neighbours: the
    first 2N + 2B + N names (N sites, B bonds) belong to the constraints of the 72-qubit experiment,
    the last 2B to opposite spins.
    """
    pairs = constrained_pairs(Lx, True, Ly) if pairs is None else pairs
    modes = [f"{spin}{x}{y}" for spin in "ud" for x in range(Lx) for y in range(Ly or Lx)]
    return [f"Z_{m}" for m in modes] + [f"ZZ_{modes[a]}_{modes[b]}" for a, b in pairs]


def features(samples, pairs):
    """Z of every mode and ZZ of every pair, one row per sample, with Z = 1 - 2n."""
    Z = (1 - 2 * samples.reshape(len(samples), -1)).astype(np.float64)
    return np.concatenate([Z, Z[:, pairs[:, 0]] * Z[:, pairs[:, 1]]], 1)


def averages(samples, pairs):
    """Mean of `features` over the samples."""
    Z = (1 - 2 * samples.reshape(len(samples), -1)).astype(np.float64)
    return np.append(Z.mean(0), (Z.T @ Z / len(Z))[pairs[:, 0], pairs[:, 1]])


def right_particle_numbers(samples, L):
    up, down = PARTICLES[L]
    return (samples[:, 0].sum(1) == up) & (samples[:, 1].sum(1) == down)


def unpack(masks, n_sites):
    """Bit masks of shape (shots, 2) to samples of shape (shots, 2, sites)."""
    masks = masks.astype(np.uint64)
    return ((masks[..., None] >> np.arange(n_sites, dtype=np.uint64)) & np.uint64(1)).astype(np.int8)


class PairLines:
    """Sums of the line over the holon-doublon pairs of a sample, on any lattice.

    A subclass sets the sites `u` and `v` of every bond, the sites `i` and `j` and the `distance` of every pair, and the
    `distances` to report. `path_weight[p, b]` is the fraction of the shortest paths of pair p that use bond b. The spin
    vanishes on the holon and on the doublon, so the first and the last bond of a path drop out by themselves.
    """

    chunk = 10000  # samples at a time

    def sums(self, samples):
        """For every shot and distance: sum of the line over the pairs, and number of pairs."""
        lines, pairs = [], []
        for start in range(0, len(samples), self.chunk):
            up = samples[start : start + self.chunk, 0].astype(np.float32)
            down = samples[start : start + self.chunk, 1].astype(np.float32)
            spin = (up - down) / 2
            present = ((1 - up) * (1 - down))[:, self.i] * (up * down)[:, self.j]
            line = present * ((spin[:, self.u] * spin[:, self.v]) @ self.path_weight.T)
            groups = [self.distance == M for M in self.distances]
            lines.append(np.stack([line[:, g].sum(1) for g in groups], 1))
            pairs.append(np.stack([present[:, g].sum(1) for g in groups], 1))
        return np.concatenate(lines), np.concatenate(pairs)


class LineEstimator(PairLines):
    r"""The line of Eq. (1), as a positive number |V_hd(M)| for the distances M = 3, ..., Lx + Ly - 2."""

    def __init__(self, Lx, Ly=None):
        Ly = Ly or Lx
        self.distances, B = np.arange(3, Lx + Ly - 1), bonds(Lx, Ly)
        number = {b: k for k, b in enumerate(B)}
        self.u, self.v = np.array(B).T
        holon, doublon, distance, weight = [], [], [], []
        for x0, y0, x1, y1 in itertools.product(range(Lx), range(Ly), repeat=2):
            nx, ny = abs(x1 - x0), abs(y1 - y0)
            if nx + ny < 3:
                continue
            step_x, step_y = np.sign(x1 - x0), np.sign(y1 - y0)
            w = np.zeros(len(B), np.float32)
            for a, b in itertools.product(range(nx + 1), range(ny + 1)):
                here = (x0 + step_x * a) * Ly + y0 + step_y * b
                for da, db in ((1, 0), (0, 1)):
                    if a + da <= nx and b + db <= ny:
                        there = (x0 + step_x * (a + da)) * Ly + y0 + step_y * (b + db)
                        paths = comb(a + b, a) * comb(nx + ny - a - b - 1, nx - a - da)
                        w[number[min(here, there), max(here, there)]] += paths / comb(nx + ny, nx)
            holon.append(x0 * Ly + y0)
            doublon.append(x1 * Ly + y1)
            distance.append(nx + ny)
            weight.append(w)
        self.i, self.j, self.distance = map(np.array, (holon, doublon, distance))
        self.path_weight = np.array(weight)

    def per_shot(self, samples):
        """Average over the pairs of a shot. A shot without a pair counts as zero, as in the experiment."""
        line, pairs = self.sums(samples)
        return -np.where(pairs > 0, line / np.maximum(pairs, 1), 0)

    def __call__(self, samples, weights=None):
        """Average over shots, with the reading of the 72-qubit experiment."""
        values = self.per_shot(samples).astype(np.float64)
        return values.mean(0) if weights is None else weights @ values

    def spins_on_bonds(self, samples):
        """Fraction of the M - 2 interior bonds that have a spin at both ends, over all pairs."""
        up, down = samples[:, 0].astype(np.float32), samples[:, 1].astype(np.float32)
        single = up * (1 - down) + down * (1 - up)
        present = ((1 - up) * (1 - down))[:, self.i] * (up * down)[:, self.j]
        both = present * ((single[:, self.u] * single[:, self.v]) @ self.path_weight.T)
        return float(both.sum() / (present * (self.distance - 2)).sum())


def relative_rms(values, reference):
    """Root of sum (values - reference)^2 over sum reference^2."""
    values, reference = np.ravel(values), np.ravel(reference)
    return float((((values - reference) ** 2).sum() / (reference**2).sum()) ** 0.5)
