"""Every arrangement of two charges and five spin pairs on an open 4 x 3 lattice. Writes arrangements.csv.

The paper studies three arrangements on 5 x 4 sites in detail. Here all 123 arrangements of the smaller lattice are
evolved exactly with QuSpin and SciPy. Mirror images have the same lines, which leaves 36 kinds with `images`
arrangements each. The random model with the densities, the on-site and all neighbour correlations of each state
is summed over all configurations. Nothing is sampled, so there are no statistical errors.

`pairs` says whether the pairs of neighbouring spins are singlets, as in the 72-qubit experiment, or triplets with
S^z = 0, as in the trapped-ion experiment. `charges` says whether the two other sites are both empty or hold a holon
and a doublon. Exchanging holon and doublon gives the same lines, because half filling is symmetric.

`line`, `per_pair` and `pairs` are defined as in open_lattice.py. `exact` is the state and `random` the random model.

Without options the script repeats one arrangement of each kind of charges and pairs at U = 4 without flux.
"""

import itertools

import numpy as np

from common import Clock, compare, finish, flat, options, parallel
from hdlines.lattice import LineEstimator, constrained_pairs, features
from hdlines.open_lattice import OpenLattice, arrangements
from hdlines.small_systems import evolve_with_model, hubbard, pair_product

Lx, Ly = 4, 3
TIMES = 0.6, 0.8, 1.0, 1.2
COLUMNS = "line", "per_pair", "pairs"
STATES = {  # pairs, charges: interactions
    ("singlets", "two_holes"): (0, 4, 8),
    ("singlets", "holon_doublon"): (0, 4),
    ("triplets", "two_holes"): (0, 4),
    ("triplets", "holon_doublon"): (0, 4),
}


def rows(job):
    """Lines of the exact states and of their random models for one arrangement, flux and interaction."""
    number, sites, images, pairs, charges, flux, U = job
    lattice, N = OpenLattice(Lx, Ly, flux, sites), Lx * Ly
    others = sorted(set(range(N)) - set(itertools.chain(*lattice.singlets)))
    doublons = others[:1] if charges == "holon_doublon" else []
    h, up_and_down = lattice.hopping(), (len(sites) + len(doublons),) * 2
    hops = [[h[i, j], i, j] for i in range(N) for j in range(N) if h[i, j]]
    H, states, basis = hubbard(N, up_and_down, hops, float(U))
    F, estimator = features(states, constrained_pairs(Lx, True, Ly)), LineEstimator(Lx, Ly)
    line, count = estimator.sums(states)
    single = np.where(count > 0, line / np.maximum(count, 1), 0)

    def averages(weight):
        return weight @ single, weight @ line / (weight @ count), weight @ count

    psi = pair_product(N, lattice.singlets, [], basis, doublons, pairs == "triplets")
    found = []
    for t, weight, model in evolve_with_model(H, psi, F, TIMES):
        values = {"exact": averages(weight), "random": averages(model)}
        found += [
            dict(arrangement=number, images=images, pairs=pairs, charges=charges, U=U, flux=flux, time=t)
            | dict(distance=int(M))
            | {f"{kind}_{name}": values[kind][c][k] for kind in values for c, name in enumerate(COLUMNS)}
            for k, M in enumerate(estimator.distances)
        ]
    return found


def main():
    args, clock = options(__doc__), Clock()
    kinds = [(k, sites, images) for k, (sites, images) in enumerate(arrangements(Lx, Ly).items())]
    jobs = [
        (*kind, *state, flux, U)
        for state, interactions in STATES.items()
        for kind, flux, U in itertools.product(kinds, ("0", "pi"), interactions)
    ]
    if not args.all:
        jobs = [job for job in jobs if job[0] == 0 and job[-2:] == ("0", 4)]
    found = flat(parallel(rows, jobs, args.workers))
    keys = "arrangement", "pairs", "charges", "U", "flux", "time", "distance"
    tolerances = {f"{kind}_{name}": 2e-6 for kind in ("exact", "random") for name in COLUMNS}
    finish(compare("arrangements.csv", found, keys, tolerances), clock)


if __name__ == "__main__":
    main()
