"""Spin correlation of a bond on the path between two charges, against the same bond elsewhere."""

import itertools
from math import comb

import numpy as np

from .contrast import jackknife_error
from .lattice import bonds


class PathBonds:
    """For every ordered pair of sites: share of shortest paths that use a bond, and bonds away from all paths."""

    def __init__(self, L, largest_distance=4):
        B = bonds(L)
        self.u, self.v = np.array(B).T
        number = {b: k for k, b in enumerate(B)}
        rows = []
        for x0, y0, x1, y1 in itertools.product(range(L), repeat=4):
            dx, dy = x1 - x0, y1 - y0
            M = abs(dx) + abs(dy)
            if not 1 <= M <= largest_distance:
                continue
            on, touched, n_paths = np.zeros(len(B)), np.zeros(len(B), bool), comb(M, abs(dx))
            for along_x in itertools.combinations(range(M), abs(dx)):
                x, y, path = x0, y0, [x0 * L + y0]
                for k in range(M):
                    x, y = (x + np.sign(dx), y) if k in along_x else (x, y + np.sign(dy))
                    path.append(x * L + y)
                for a, b in itertools.pairwise(path[1:-1]):
                    on[number[min(a, b), max(a, b)]] += 1 / n_paths
                touched |= np.isin(self.u, path) | np.isin(self.v, path)
            rows.append((path[0], path[-1], M, on, ~touched))
        i, j, distance, on, away = zip(*rows, strict=True)
        self.i, self.j, self.distance = map(np.array, (i, j, distance))
        self.on, self.away = np.array(on), np.array(away)

    def sums(self, samples):
        up, down = samples[:, 0].astype(np.float64), samples[:, 1].astype(np.float64)
        present = ((1 - up) * (1 - down))[:, self.i] * (up * down)[:, self.j]
        spin = (up - down) / 2
        return present.sum(0), present.T @ (spin[:, self.u] * spin[:, self.v])

    def on_and_away(self, sums, M):
        """<S^z S^z> per bond on the paths at distance M, and for the same bonds away from all paths."""
        n, products = sums
        at = self.distance == M
        use = self.on[at].T @ n[at]
        elsewhere = (self.away * products).sum(0) / (self.away * n[:, None]).sum(0)
        return np.array([(self.on[at] * products[at]).sum(), use @ elsewhere]) / use.sum()

    def with_error(self, samples, M, n_blocks=16):
        blocks = [self.sums(s) for s in np.array_split(samples, n_blocks)]
        total = [sum(parts) for parts in zip(*blocks, strict=True)]
        reduced = [self.on_and_away([t - b for t, b in zip(total, block, strict=True)], M) for block in blocks]
        return self.on_and_away(total, M), jackknife_error(reduced)
