"""A lower bound for C(1) + C(sqrt2)/2 in every mixture of Gaussian states with positive weights, and the measurements below it.

supplementary/bound.md has the derivation. The bound is -a/3000 for a disk of radius 6.5 lattice spacings, the region of the
experiment, with any centre. Positivity of the matrices is verified in integers, so rounding cannot affect the result.

usage: bound.py [a]        a = 561 passes, smaller values fail
"""
import sys
from itertools import product

import numpy as np

RADIUS = 6.5


def disks(radius=RADIUS, boxes=32):
    """Every set of lattice sites in a disk with an arbitrary centre, up to translations and reflections, and possibly some more sets.

    The centre is reduced to 0 <= y <= x <= 1/2. In each small box of centres, sites that may or may not be inside are taken both ways.
    """
    diameter, r = int(2 * radius), int(radius) + 1
    sites = np.mgrid[-r:r + 1, -r:r + 1].reshape(2, -1).T
    squared = 4 * (sites**2).sum(axis=1)
    seen = {(squared < diameter**2).tobytes(), (squared <= diameter**2).tobytes()}
    for i in range(boxes):
        for j in range(i + 1):
            p = 2 * boxes * sites - np.array([i, j])
            nearest = ((p - (sites > 0)) ** 2).sum(axis=1)
            furthest = ((p - (sites <= 0)) ** 2).sum(axis=1)
            mask = furthest < (boxes * diameter) ** 2
            unknown = np.flatnonzero((nearest <= (boxes * diameter) ** 2) & ~mask)
            for choice in product((False, True), repeat=len(unknown)):
                mask[unknown] = choice
                seen.add(mask.tobytes())
    return [sites[np.frombuffer(m, bool)] for m in sorted(seen)]


def denominators(sites, axial, diagonal):
    """Reciprocal weights of ordered pairs in C(1) + C(sqrt2)/2: uniform per shell, or first uniform per direction. Zero means absent."""
    delta = sites[:, None] - sites[None, :]
    d2 = (delta**2).sum(axis=-1)
    den = np.zeros_like(d2)
    for k, by_direction, split in ((1, axial, delta[..., 0] == 0), (2, diagonal, delta[..., 0] == delta[..., 1])):
        shell = d2 == k
        groups = [shell & split, shell & ~split] if by_direction else [shell]
        for group in groups:
            den[group] = k * len(groups) * group.sum()
    return den


def certified(den, a, scale=2**22):
    """True if n D + (a/1000) I is positive definite and 3 n D_ij <= 2 a/1000, verified in integers."""
    n, edges = len(den), den > 0
    if (3000 * n > 2 * a * den[edges]).any():
        return False
    try:
        trial = np.linalg.cholesky(n * edges / np.maximum(1, den) + (a / 1000 - 0.0002) * np.eye(n))
    except np.linalg.LinAlgError:
        return False
    factor = np.rint(scale * trial).astype(np.int64)
    lower = np.zeros_like(den, dtype=np.int64)
    lower[edges] = (scale**2 * n) // den[edges]
    np.fill_diagonal(lower, (scale**2 * a) // 1000)
    residual = lower - factor @ factor.T
    diagonal = np.diag(residual).copy()
    np.fill_diagonal(residual, 0)
    return bool((diagonal > np.abs(residual).sum(axis=1) + edges.sum(axis=1)).all())  # each entry was rounded down by less than one


def check(a):
    """Number of disks and of failed matrices."""
    windows = disks()
    return len(windows), sum(not certified(denominators(w, *split), a) for w in windows for split in product((False, True), repeat=2))


if __name__ == "__main__":
    a = int(sys.argv[1]) if len(sys.argv) > 1 else 561
    count, failed = check(a)
    print(f"C(1) + C(sqrt2)/2 >= {-a / 3000:.4f} for {count} disks:", "verified" if not failed else f"fails for {failed} of {4 * count} matrices")
