"""Singlets or triplets on 3 x 4 tori with the boundary of the trapped-ion experiment. Writes small_tori.csv.

`arrangements.py` exchanges singlets and triplets on an open lattice. Here the same is done on four small tori that
close antiperiodically after four sites along y, as the lattice of the experiment does. Along x they close after three
sites, with a shift by 0 or 1 sites along y and the phase 1 or i. The names of the shapes follow clusters.py.
As there, the state has one or no holon-doublon pair, and spin pairs everywhere else. The paper quotes the two
kinds of runs separately.

The states are evolved exactly with QuSpin and SciPy. The random model with the densities, the on-site and all
neighbour correlations of each state is summed over all configurations. Nothing is sampled, so there are no
statistical errors. The lines are those at distance 3. A sample without a pair counts as zero.

Without options the script repeats the singlets and the triplets on one torus with the pair at U = 4.
"""

import itertools

from common import Clock, compare, finish, flat, options, parallel
from hdlines.lattice import features
from hdlines.small_systems import evolve_with_model, hubbard, pair_product
from hdlines.torus import Torus, TorusLines

TIMES = 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0
SHAPES = {
    "3x4": dict(shift=0, twist=1),
    "3x4 i": dict(shift=0, twist=1j),
    "(3,1)": dict(shift=1, twist=1),
    "(3,1) i": dict(shift=1, twist=1j),
}


def rows(job):
    """Lines of the exact states and of their random models for one torus and initial state."""
    pairs, U, shape, initial_pair = job
    torus = Torus(3, 4, **SHAPES[shape], doublon=(1, 2) if initial_pair else None)
    N, h = torus.n_sites, torus.hopping()
    hops = [[h[i, j], i, j] for i in range(N) for j in range(N) if h[i, j]]
    H, states, basis = hubbard(N, (N // 2, N // 2), hops, float(U))
    F, line = features(states, torus.neighbour_pairs()), TorusLines(torus).per_shot(states)[:, 0].astype(float)
    psi = pair_product(N, torus.dimers, [], basis, [torus.doublon] if initial_pair else [], pairs == "triplets")
    found = []
    for t, weight, model in evolve_with_model(H, psi, F, TIMES):
        found.append(
            dict(pairs=pairs, U=U, shape=shape, initial_pair=initial_pair, time=t, distance=3)
            | dict(exact_line=weight @ line, random_line=model @ line)
        )
    return found


def main():
    args, clock = options(__doc__), Clock()
    jobs = list(itertools.product(("singlets", "triplets"), (4, 0), SHAPES, (1, 0)))
    if not args.all:
        jobs = [job for job in jobs if job[1:] == (4, "(3,1) i", 1)]
    found = flat(parallel(rows, jobs, args.workers))
    keys = "pairs", "U", "shape", "initial_pair", "time", "distance"
    finish(compare("small_tori.csv", found, keys, dict(exact_line=2e-6, random_line=2e-6)), clock)


if __name__ == "__main__":
    main()
