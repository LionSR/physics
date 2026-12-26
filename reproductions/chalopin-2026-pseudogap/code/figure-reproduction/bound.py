r"""A lower limit for the spin correlations in mixtures of Gaussian states, and the measurements below it.

usage: bound.py [output folder]        default: generated/

`supplementary/bound.md` has the proof. In every mixture of Gaussian states with
positive weights that is symmetric under spin rotations, the correlations obey
$$\sum_{i\ne j}A_{ij}C_{ij}\ge-\mathrm{tr}(A)/3,$$
if $A$ is positive semidefinite and $3|A_{ij}|\le A_{ii}+A_{jj}$. The program takes
$A=W^TW$, where the rows of $W$ contain the pattern $(1,2,1)^T(1,2,1)$ at every
position on the 145 sites of the experiment. All conditions are checked in
integers. The sum then contains only the five shortest distances.
"""
import sys
from functools import reduce
from pathlib import Path

import numpy as np

from common import GENERATED, read
from compare import save_table

KERNEL = {1: 24, 2: 16, 4: 6, 5: 4, 8: 1}
"""Entries of A for two sites at this squared distance. The diagonal is 36, and all other entries vanish."""
BOUND = -1 / 3
FIDELITY = 0.981
"""Mean probability to detect an atom, from the paper. The published correlations are divided by its square."""
PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def region():
    """The 145 sites with x^2 + y^2 < 49, and all positions of the pattern, including those that overlap the edge."""
    grid = np.mgrid[-7:8, -7:8].reshape(2, -1).T
    return grid[(grid**2).sum(1) < 49], grid


def weights():
    """Weight of the mean correlation at each squared distance in the sum B, which is normalized by tr(A)."""
    sites, positions = region()
    W = np.maximum(2 - np.abs(positions[:, None] - sites), 0).prod(-1)
    A, d2 = W.T @ W, ((sites[:, None] - sites) ** 2).sum(-1)
    expected = np.select([d2 == 0, *(d2 == d for d in KERNEL)], [36, *KERNEL.values()], 0)
    off = ~np.eye(len(sites), dtype=bool)
    if len(sites) != 145 or not np.array_equal(A, expected) or (3 * np.abs(A[off]) > 2 * 36).any():
        raise ArithmeticError("The matrix does not satisfy the conditions of the bound.")
    return {d: k * int((d2 == d).sum()) / int(np.trace(A)) for d, k in KERNEL.items()}


def data_sets():
    """The sum B of every data set, and B with all five correlations at the upper end of their error bars."""
    w, sets = weights(), {}
    for r in read("measurements.csv"):
        if r["d2"] in w:
            sets.setdefault((r["T"], r["delta"]), {})[r["d2"]] = r
    if len(sets) != 119 or any(len(s) != len(w) for s in sets.values()):
        raise ValueError("Expected 119 data sets with five distances each.")
    names, factors = sorted(sets), np.array(list(w.values()))
    B, width = (np.array([[sets[n][d][k] for d in w] for n in names]) @ factors for k in ("value", "err_ssFlip"))
    return [{"T": T, "delta": delta, "first_row": int(sets[T, delta][1]["row"]), "B": float(b), "width": float(e), "upper": float(b + e),
             "below_bound": bool(b + e < BOUND)} for (T, delta), b, e in zip(names, B, width)]


def below(table, bars=1, factor=1.0):
    """Number of data sets below the limit after adding some error bars, with all correlations multiplied by a factor."""
    return sum(factor * (r["B"] + bars * r["width"]) < BOUND for r in table)


def antiferromagnet():
    """The sum B of a perfect order of alternating spins, averaged over all directions. This is a mixture of Gaussian states."""
    return sum((-1) ** d * w for d, w in weights().items()) / 3


def singlets():
    """Number of singlets on pairs of neighbours along the rows of the region, number of empty sites, and the sum B."""
    left, count = {tuple(s) for s in region()[0].tolist()}, 0
    for x, y in sorted(left, key=lambda s: s[::-1]):
        if {(x, y), (x + 1, y)} <= left:
            left -= {(x, y), (x + 1, y)}
            count += 1
    return count, len(left), -2 * count * KERNEL[1] / (36 * 145)


def spins(sites):
    """Annihilation operators and the vectors 2S of a few sites, as matrices on all occupations."""
    lower, sign = np.array([[0, 1], [0, 0]]), np.diag([1, -1])
    c = [reduce(np.kron, [sign] * k + [lower] + [np.eye(2)] * (2 * sites - k - 1)) for k in range(2 * sites)]
    return np.array(c), np.array([[quadratic(s, np.array(c[2 * i:2 * i + 2])) for s in PAULI] for i in range(sites)])


def quadratic(h, c, paired=False):
    """The operator with the matrix h between creation operators on the left and annihilation (or creation) operators on the right."""
    raised = c.transpose(0, 2, 1)
    return (raised @ np.tensordot(h, raised if paired else c, 1)).sum(0)


def correlations(rho, S):
    """Spin correlations C_ij of a density matrix after an average over all directions of the spins."""
    return np.tensordot(rho @ S, S.transpose(0, 1, 3, 2), ((1, 2, 3),) * 2).real / 3


def random_states(sites=2, trials=1500, seed=1):
    """Smallest distance from the limit, in units of tr(A), for random Gaussian states and random matrices A that obey the conditions."""
    rng, (c, S), margin = np.random.default_rng(seed), spins(sites), []
    for _ in range(trials):
        h, d = rng.normal(size=(2, 2 * sites, 2 * sites, 2)) @ (1, 1j)
        H = quadratic(h, c) + rng.integers(2) * quadratic(d - d.T, c, paired=True)
        e, v = np.linalg.eigh(rng.choice([0.1, 0.5, 2, 20]) * (H + H.conj().T))
        p = np.exp(e[0] - e)
        W = rng.normal(size=(sites, sites))
        A = W.T @ W
        diagonal = np.diag(np.diag(A))
        largest = np.max(3 * abs(A - diagonal) / np.add.outer(np.diag(A), np.diag(A)))
        A = diagonal + (A - diagonal) / max(largest, 1)
        C = correlations((v * p) @ v.conj().T / p.sum(), S)
        margin.append((np.sum((A - np.diag(np.diag(A))) * C) + np.trace(A) / 3) / np.trace(A))
    return min(margin)


def bonding_pair():
    """Correlation of two sites with two atoms in the symmetric orbital. The limit for two sites is -1/2."""
    c, S = spins(2)
    vacuum = np.eye(16)[0]
    state = (c[1] + c[3]).T @ (c[0] + c[2]).T @ vacuum / 2
    return correlations(np.outer(state, state), S)[0, 1]


def main(output):
    table = data_sets()
    save_table(output / "bounds.csv", table, 15)
    for bars in (0, 1, 2):
        print(f"{below(table, bars)} of {len(table)} data sets lie below the limit after adding {bars} times the error bar")
    print(f"without the correction for lost atoms: {below(table, 0, FIDELITY**2)} with 0 and {below(table, 1, FIDELITY**2)} with 1 error bar added")
    print(f"antiferromagnet with all directions: B = {antiferromagnet():.4f}, close to the limit")
    print("{} singlets and {} empty sites, not a mixture of Gaussian states: B = {:.4f}, below the limit".format(*singlets()))
    print(f"two atoms in the bonding orbital: C = {bonding_pair():.4f}, equal to the limit -1/2 for two sites")
    print(f"random Gaussian states on two and three sites: smallest distance from the limit {random_states():.3f} and {random_states(3, 200):.3f}")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else GENERATED)
