"""Exact clusters of 20 sites without hardware noise, for the trapped-ion experiment. Writes four tables.

local_values_clusters.csv  <Z> of all modes, <ZZ> of the two spins of a site and of all neighbours
cluster_lines.csv          lines at distances 3 and 4 before and after shuffling the sites of every sample
cluster_loops.csv          closed loops before and after shuffling, averaged over 1 <= t <= 2
cluster_random.csv         lines of the random model with the local values of the first table. Constraints:
                             paper           densities, the two spins of a site and neighbours of equal spin,
                                             as in the 72-qubit experiment
                             all_neighbours  with neighbours of opposite spin added

The clusters have the lattice, the kind of boundary and the initial state of the experiment, with and
without its holon-doublon pair. The paper mixes the two with weights 20/28 and 8/28, which gives one pair
on 28 sites. In the lines a sample without a pair at a distance counts as zero. `samples_with_pair` is the share
of the other samples.

At U = 0 the samples come from the determinant sampler. The local values are exact there, and samples_rms_z in
the first table is the rms deviation of the samples from them in standard errors. In 40% of the steps the sampler
moves two particles at once. The other moves, of one particle or an exchange of two opposite spins, do not reach all
configurations of the clusters without a shift if there is no initial pair: at t = pi / sqrt(8) = 1.11 every particle
has gone to a neighbouring row, and the numbers of particles in the rows can only change if two move at once.

At U = 4 the samples come from state vectors with 3.4e10 amplitudes, which need about 300 GB of memory. Their time step is 0.1. The option `--state-vectors` runs them and nothing
else; it is meant for a large computer. One of the eight runs took 48 to 94 minutes on 72 cores, all together
about 600 core hours. The random models take the local values from data/. To use new state vectors, first copy
the complete generated/local_values_clusters.csv to data/.
Without options the script checks the state-vector program on 12 sites against QuSpin and repeats the run
without the pair at U = 0 and t = 1.1 on one cluster and four random models. With `--all` it repeats all runs at U = 0 and all random models. `--all`
and `--state-vectors` complete each other: the second run keeps the rows of the first in generated/.
"""

import sys
from math import comb

import numpy as np

from common import Clock, agrees_with_exact, compare, finish, flat, options, parallel
from hdlines import random_model, small_systems, state_vector, tables
from hdlines.dimers import mean_and_error
from hdlines.lattice import averages
from hdlines.torus import Torus, TorusLines, shuffle_sites

TIMES = tuple(round(0.6 + 0.1 * k, 1) for k in range(15))
SHAPES = {
    "5x4": dict(shift=0, twist=1),
    "5x4 i": dict(shift=0, twist=1j),
    "(5,2)": dict(shift=2, twist=1),
    "(5,1) i": dict(shift=1, twist=1j),
}
LOOPS = [(p, area) for p in range(4, 15, 2) for area in range(p // 2 - 1, p * p // 16 + 1)]  # perimeter and area
KEY = ("U", "shape", "initial_pair")


def cluster(shape, with_pair):
    return Torus(5, 4, **SHAPES[shape], doublon=(2, 2) if with_pair else None)


def line_estimator(torus):
    """Lines at distances 3 and 4. The cluster (5,2) has no pairs at distance 4."""
    distances = TorusLines(torus, (3, 4)).distance
    return TorusLines(torus, tuple(M for M in (3, 4) if M in distances))


def line_and_pairs(estimator, samples):
    """For every sample and distance: the line, which is zero without a pair, and whether there is a pair."""
    line, number = estimator.sums(samples)
    return np.where(number > 0, line / np.maximum(number, 1), 0), number > 0


def analyze(U, shape, with_pair, samples):
    """Rows of the first three tables. `samples` maps times to arrays (blocks, samples, 2, sites).

    The blocks are independent. They are the units for the errors.
    """
    torus, key = cluster(shape, with_pair), dict(U=U, shape=shape, initial_pair=int(with_pair))
    estimator, pairs, names = line_estimator(torus), torus.neighbour_pairs(), torus.value_names()
    values, lines = [], []
    for t, blocks in samples.items():
        flat_samples = blocks.reshape(-1, *blocks.shape[2:])
        if U == 0:
            propagator = torus.propagator(t)
            local, deviation = torus.exact_averages(propagator), torus.deviation(propagator, blocks)
        else:
            local, deviation = averages(flat_samples, pairs), None
        values.append(key | dict(time=t) | dict(zip(names, local, strict=True)) | dict(samples_rms_z=deviation))
        line, with_a_pair = line_and_pairs(estimator, flat_samples)
        shuffled = estimator.per_shot(shuffle_sites(flat_samples, np.random.default_rng(round(10 * t))))
        columns = {}
        for name, v in (("line", line), ("shuffled", shuffled), ("samples_with_pair", with_a_pair)):
            columns[name], columns[f"{name}_error"] = mean_and_error(v.reshape(*blocks.shape[:2], -1).mean(1))
        lines += [
            key | dict(time=t, distance=M) | {name: v[k] for name, v in columns.items()}
            for k, M in enumerate(estimator.distances)
        ]
    return values, lines, loop_rows(key, torus.closed_loops(LOOPS), {t: s for t, s in samples.items() if t >= 1})


def free_of_doublons(samples, loops):
    """Probability that a loop meets no doublon, averaged over the loops of every shape.

    Returns it for the samples and for all orders of their sites, where it is binom(N - D, p) / binom(N, p)
    for a sample with D doublons and a loop with p sites.
    """
    N, doublons = samples.shape[-1], samples.prod(1)
    inside = np.bincount(doublons @ (1 << np.arange(N)), minlength=1 << N).reshape((2,) * N)
    for axis in range(N):
        inside = inside.cumsum(axis)
    inside = inside.ravel() / len(samples)  # inside[S]: all doublons lie in the set S of sites
    measured = [inside[(1 << N) - 1 - (1 << sites).sum(1)].mean() for sites in loops.values()]
    share = np.bincount(doublons.sum(1), minlength=N + 1) / len(samples)
    shuffled = [sum(w * comb(N - D, p) for D, w in enumerate(share)) / comb(N, p) for p, _ in loops]
    return np.array([measured, shuffled])


def loop_rows(key, loops, samples, blocks=16):
    """Averages over the times in `samples`. The errors come from the scatter between blocks."""
    values = []
    for s in samples.values():
        parts = [free_of_doublons(part, loops) for part in s.reshape(blocks, -1, *s.shape[2:])]
        values.append([np.append(v, v[:1] - v[1:], axis=0) for v in parts])
    mean, error = np.mean(values, (0, 1)), np.std(values, 1, ddof=1) / blocks**0.5
    error = (error**2).sum(0) ** 0.5 / len(samples)
    window = dict(first_time=min(samples), last_time=max(samples))
    columns = "value", "shuffled", "difference"
    return [
        key
        | window
        | dict(perimeter=p, area=area, loops=len(sites))
        | dict(zip(columns, mean[:, k], strict=True))
        | dict(difference_error=error[2, k])
        for k, ((p, area), sites) in enumerate(loops.items())
    ]


def free_fermions(job):
    """The rows at U = 0. The chains are the blocks."""
    shape, with_pair, times = job
    torus = cluster(shape, with_pair)
    settings = dict(threads=4, chains=32, burn_in=2000, keep=3200, stride=10, two_at_once=0.4, seed=11)
    return analyze(0, shape, with_pair, {t: torus.sample(torus.propagator(t), **settings) for t in times})


def interacting(threads):
    """The rows at U = 4 from state vectors."""
    out = []
    for shape in SHAPES:
        for with_pair in (True, False):
            torus = cluster(shape, with_pair)
            samples, _ = state_vector.run(torus.program(4.0, TIMES), torus.initial_state(), threads)
            out.append(analyze(4, shape, with_pair, {t: in_blocks(samples[f"t{t:.3f}"]) for t in TIMES}))
    return out


def in_blocks(samples, blocks=400):
    """Independent samples in random order, as an array (blocks, samples, 2, sites). The program returns them sorted."""
    order = np.random.default_rng(0).permutation(len(samples))
    return samples[order].reshape(blocks, -1, *samples.shape[1:])


def random_lines(job):
    """Lines of the random model that has the local values of one exact run. The errors come from 20 blocks."""
    U, shape, with_pair, t, constraints = job
    key = dict(U=U, shape=shape, initial_pair=int(with_pair), time=t)
    torus, (row,) = cluster(shape, with_pair), tables.read("local_values_clusters.csv", **key)
    N, pairs = torus.n_sites, torus.neighbour_pairs(constraints == "all_neighbours")
    target = np.array([row[name] for name in torus.value_names()[: 2 * N + len(pairs)]])
    (samples, residual), estimator = random_model.matched_samples(target, pairs, round(10 * t)), line_estimator(torus)
    columns = {}
    for name, v in zip(("line", "samples_with_pair"), line_and_pairs(estimator, samples), strict=True):
        columns[name], columns[f"{name}_error"] = mean_and_error(v.reshape(20, -1, len(estimator.distances)).mean(1))
    return [
        key
        | dict(constraints=constraints, distance=M)
        | {name: v[k] for name, v in columns.items()}
        | dict(largest_residual=residual)
        for k, M in enumerate(estimator.distances)
    ]


def main():
    clock, heavy = Clock(), "--state-vectors" in sys.argv
    if heavy:
        fine, results = True, interacting(72)
    else:
        args = options(__doc__)
        times = TIMES if args.all else (1.1,)
        jobs = [(shape, k, times) for shape in SHAPES for k in (True, False)]
        results = [free_fermions(job) for job in (jobs if args.all else jobs[1:2])]
        jobs = [
            (U, s, k, t, c)
            for c in ("all_neighbours", "paper")
            for U in (0, 4)
            for s in SHAPES
            for k in (1, 0)
            for t in TIMES
        ]
        rows = flat(parallel(random_lines, jobs if args.all else jobs[:: len(jobs) // 4], args.workers))
        key = (*KEY, "time", "constraints", "distance")
        fine = compare("cluster_random.csv", rows, key, five_errors("line", "samples_with_pair")) & small_cluster()
    values, lines, loops = (flat(r[k] for r in results) for k in range(3))
    names, keep = [name for name in values[0] if name.startswith("Z")], heavy or args.all
    limits = dict.fromkeys(names[::20], lambda r: 0.02 if r["U"] else 2e-6)
    fine &= compare("local_values_clusters.csv", values, (*KEY, "time"), limits, keep=keep)
    limits = five_errors("line", "shuffled", "samples_with_pair")
    fine &= compare("cluster_lines.csv", lines, (*KEY, "time", "distance"), limits, keep=keep)
    if not heavy:
        fine &= agrees_with_exact([r["samples_rms_z"] for r in values])
    if keep:
        fine &= compare("cluster_loops.csv", loops, (*KEY, "perimeter", "area"), five_errors("difference"), keep=keep)
    finish(fine, clock)


def five_errors(*names):
    """Largest accepted difference of every column, as functions of a row."""
    return {name: lambda r, name=name: 5 * r[f"{name}_error"] for name in names}


def small_cluster():
    """The state-vector program on a 3 x 4 cluster at U = 4, against QuSpin."""
    exact_values, values, error = small_systems.cluster_3x4()
    print(
        f"3 x 4 cluster, U = 4, t = 1: doublons {values[0]:.4f}, QuSpin {exact_values[0]:.4f}; "
        f"line {values[1]:.5f}({error:.5f}), QuSpin {exact_values[1]:.5f}"
    )
    return abs(values[0] - exact_values[0]) < 0.005 and abs(values[1] - exact_values[1]) < 4 * error


if __name__ == "__main__":
    main()
