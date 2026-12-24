"""String contrast: a connected charge-charge-spin correlation, Eq. (5).

C(m; i, j) = <mu_m>_{h_i d_j} - <mu_m>_{h_i} - <mu_m>_{d_j} + <mu_m>, where mu_m is
the spin at site m relative to the initial Neel pattern. The contrast is the average
of C over the sites on the shortest paths from i to j minus the average over the
sites next to these paths.
"""

from math import comb

import numpy as np


class Pairs:
    """Ordered pairs of sites with the weights of the sites on and next to the shortest paths."""

    def __init__(self, L, largest_distance=6):
        xy = np.array([(x, y) for x in range(L) for y in range(L)])
        dx, dy = np.abs(xy[:, None] - xy[None]).transpose(2, 0, 1)
        d = dx + dy
        self.pattern = 1 - 2 * (xy.sum(1) % 2)
        self.i, self.j = np.nonzero((d > 0) & (d <= largest_distance))
        self.distance = d[self.i, self.j]
        detour = d[self.i] + d[self.j] - self.distance[:, None]
        elsewhere = (d[self.i] > 0) & (d[self.j] > 0)
        n_paths = np.vectorize(comb)(d, dx).astype(float)
        share = n_paths[self.i] * n_paths[self.j] / n_paths[self.i, self.j][:, None]
        self.on_path = ((detour == 0) & elsewhere) * share
        self.next_to_path = ((detour == 2) & elsewhere).astype(float)


def sums(samples, pairs, weights=None):
    """Weighted sums that determine all averages in C."""
    up, down = samples[:, 0].astype(np.float64), samples[:, 1].astype(np.float64)
    holon, doublon, mu = (1 - up) * (1 - down), up * down, (up - down) * pairs.pattern
    w = np.ones(len(samples)) if weights is None else weights
    both = holon[:, pairs.i] * doublon[:, pairs.j]
    return [
        w @ both,
        both.T @ (w[:, None] * mu),
        w @ holon,
        holon.T @ (w[:, None] * mu),
        w @ doublon,
        doublon.T @ (w[:, None] * mu),
        w @ mu,
        w.sum(),
    ]


def on_and_next(sums_by_time, pairs, distances=(2, 3, 4)):
    """Average of C on the paths and next to them, for every distance.

    The averages around single charges are formed at each time, then all times are pooled.
    """
    numerator, denominator = 0, 0
    for both, both_mu, holon, holon_mu, doublon, doublon_mu, mu, total in sums_by_time:
        around_holon = holon_mu / np.maximum(holon, 1e-9)[:, None]
        around_doublon = doublon_mu / np.maximum(doublon, 1e-9)[:, None]
        connected = both_mu - both[:, None] * (around_holon[pairs.i] + around_doublon[pairs.j] - mu / total)
        groups = [pairs.distance == M for M in distances]
        regions = (pairs.on_path, pairs.next_to_path)
        numerator = numerator + np.array([[(r[g] * connected[g]).sum() for r in regions] for g in groups])
        denominator = denominator + np.array([[(r[g] * both[g][:, None]).sum() for r in regions] for g in groups])
    return numerator / np.maximum(denominator, 1e-9)


def contrast(sums_by_time, pairs, distances=(2, 3, 4)):
    value = on_and_next(sums_by_time, pairs, distances)
    return value[:, 0] - value[:, 1]


def leave_one_out(blocks):
    """Sums of all blocks, and the sums without each single block."""
    total = [sum(parts) for parts in zip(*blocks, strict=True)]
    return total, [[a - b for a, b in zip(total, block, strict=True)] for block in blocks]


def contrast_with_error(totals, reduced, pairs, distances=(2, 3, 4)):
    """Contrast from all times together, and its error.

    `totals[t]` are the sums at time t and `reduced[t][b]` the sums without block b. A block
    is one compiled circuit for hardware data and a stretch of samples for simulated
    data. Blocks at different times are independent, so one block at one time is left out in turn.
    """
    variance = 0
    for t, without in enumerate(reduced):
        values = [contrast([*totals[:t], one, *totals[t + 1 :]], pairs, distances) for one in without]
        variance = variance + jackknife_error(values) ** 2
    return contrast(totals, pairs, distances), variance**0.5


def jackknife_error(reduced):
    """Error from the values with one of n blocks left out."""
    reduced = np.asarray(reduced)
    n = len(reduced)
    return ((n - 1) / n * ((reduced - reduced.mean(0)) ** 2).sum(0)) ** 0.5


def density_moments(C):
    """<n_a>, <n_a n_b> and <n_a n_b n_c> of a Slater determinant with C_ab = <c_a^+ c_b>."""
    N = len(C)
    a = np.arange(N)
    n = C.diagonal().real
    square = abs(C) ** 2
    n2 = np.outer(n, n) - square
    n2[a, a] = n
    n3 = (
        n[:, None, None] * n[None, :, None] * n[None, None, :]
        - n[:, None, None] * square[None]
        - n[None, :, None] * square[:, None, :]
        - n[None, None, :] * square[:, :, None]
        + 2 * np.einsum("ab,bc,ca->abc", C, C, C).real
    )
    n3[a, a, :] = n3[a, :, a] = n3[:, a, a] = n2
    return n, n2, n3


def product_state_sums(up_orbitals, down_orbitals, pairs):
    """The averages in C for independent Slater determinants of up and down spins, exact at U = 0.

    The arguments are the evolved orbitals as columns.
    """
    u, u2, u3 = density_moments(up_orbitals.conj() @ up_orbitals.T)
    d, d2, d3 = density_moments(down_orbitals.conj() @ down_orbitals.T)
    i, j, sign = pairs.i, pairs.j, pairs.pattern
    hole_pair_up, hole_pair_down = u[j] - u2[i, j], d[j] - d2[i, j]
    up_mu, down_mu = (u2[:, j] - u3[:, i, j]).T, (d2[:, j] - d3[:, i, j]).T
    both_mu = sign * (up_mu * hole_pair_down[:, None] - hole_pair_up[:, None] * down_mu)
    holon_mu = sign * ((u[None] - u2) * (1 - d)[:, None] - (1 - u)[:, None] * (d[None] - d2))
    doublon_mu = sign * (u2 * d[:, None] - u[:, None] * d2)
    return [hole_pair_up * hole_pair_down, both_mu, (1 - u) * (1 - d), holon_mu, u * d, doublon_mu, sign * (u - d), 1.0]
