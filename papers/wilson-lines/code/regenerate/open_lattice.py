"""Exact evolution of two holes and nine singlets on an open 5 x 4 lattice. Writes three tables.

local_values_open_lattice.csv  <Z> of all modes and <ZZ> of all pairs of modes
open_lattice_lines.csv         lines at the distances 3 to 7
open_lattice_random.csv        lines of the random model with the local values of the first table. Constraints:
                                 paper           densities, the two spins of a site and neighbours of equal
                                                 spin, as in the 72-qubit experiment
                                 all_neighbours  with neighbours of opposite spin added
                                 all_pairs       all pairs of modes at any distance. What this model misses
                                                 are correlations of three and more modes.

The states are of the kind that the 72-qubit experiment uses, without hardware noise. The column `state`
names the arrangement of the holes and singlets, see SINGLETS in hdlines/open_lattice.py. `line` averages
over samples, and a sample without a pair at a distance counts as zero, as in the experiment. `per_pair`
averages over all pairs. `pairs` is the mean number of pairs of a sample.

At U = 0 the samples come from the determinant sampler and are compared with exact local values. At U = 4 and 8
they come from state vectors with 2.8e10 amplitudes, which need about 230 GB of memory. The option `--state-vectors` runs them and nothing
else; it is meant for a large computer. One of the eight runs took 45 to 64 minutes on 72 cores, all together
about 500 core hours. The time step is 0.05. Without options the script repeats one time at U = 0 and four
random models, three at U = 4 and one at U = 8, with `--all` all times at U = 0 and all random models.
`--all` and `--state-vectors` complete each other: the second run keeps the rows of the first in generated/.
The random models take the local values from data/. To use new state vectors, first copy the complete
generated/local_values_open_lattice.csv to data/. The figures read data/ as well.
"""

import itertools
import sys

import numpy as np

from clusters import five_errors, in_blocks
from common import Clock, agrees_with_exact, compare, finish, flat, options, parallel
from hdlines import random_model, tables
from hdlines.lattice import LineEstimator, averages, constrained_pairs, value_names
from hdlines.open_lattice import OpenLattice

Lx, Ly = 5, 4
TIMES = tuple(round(0.1 * k, 1) for k in range(3, 13))
KEY = ("state", "U", "flux", "time")
SEEDS = {
    ("main", 4, "0"): 1,
    ("main", 4, "pi"): 101,
    ("main", 8, "0"): 201,
    ("main", 8, "pi"): 301,
    ("corners", 4, "0"): 1001,
    ("corners", 4, "pi"): 1101,
    ("centre", 4, "0"): 1201,
    ("centre", 4, "pi"): 1301,
}
STATES = tuple(dict.fromkeys(state for state, _, _ in SEEDS))
PAIRS = {
    "paper": constrained_pairs(Lx, False, Ly),
    "all_neighbours": np.sort(constrained_pairs(Lx, True, Ly), 1),
    "all_pairs": np.array(list(itertools.combinations(range(2 * Lx * Ly), 2)), np.int32),
}
COLUMNS = "line", "per_pair", "pairs"


def line_columns(samples):
    """Lines and errors from samples in independent blocks (blocks, samples, 2, sites), one row per distance."""
    estimator, (n_blocks, n) = LineEstimator(Lx, Ly), samples.shape[:2]
    line, pairs = (v.astype(float) for v in estimator.sums(samples.reshape(-1, *samples.shape[2:])))
    single = np.where(pairs > 0, line / np.maximum(pairs, 1), 0)
    line, pairs, single = (v.reshape(n_blocks, n, -1).sum(1) for v in (line, pairs, single))
    number, columns = np.full_like(pairs, n), {}
    for name, numerator, denominator in zip(COLUMNS, (single, line, pairs), (number, pairs, number), strict=True):
        columns[name], columns[f"{name}_error"] = ratio(numerator, denominator)
    return [dict(distance=int(M)) | {k: v[i] for k, v in columns.items()} for i, M in enumerate(estimator.distances)]


def ratio(numerator, denominator):
    """Ratio of two sums over blocks, and its error from the scatter between the blocks."""
    value, blocks = numerator.sum(0) / denominator.sum(0), len(numerator)
    scatter = ((numerator - value * denominator) ** 2).sum(0) * blocks / (blocks - 1)
    return value, scatter**0.5 / denominator.sum(0)


def analyze(state, U, flux, t, samples):
    """Rows of the first two tables for one time."""
    key, pairs = dict(state=state, U=U, flux=flux, time=t), PAIRS["all_pairs"]
    local = averages(samples.reshape(-1, *samples.shape[2:]), pairs)
    names = value_names(Lx, Ly, pairs)
    return [key | dict(zip(names, local, strict=True))], [key | row for row in line_columns(samples)]


def random_lines(job):
    """Lines of the random model that has the local values of the exact state."""
    state, U, flux, t, constraints = job
    key, pairs = dict(state=state, U=U, flux=flux, time=t), PAIRS[constraints]
    (row,) = tables.read("local_values_open_lattice.csv", **key)
    target = np.array([row[name] for name in value_names(Lx, Ly, pairs)])
    samples, residual = random_model.matched_samples(target, pairs, round(10 * t), n_samples=800000)
    rows = line_columns(samples.reshape(20, -1, *samples.shape[1:]))
    return [key | dict(constraints=constraints) | row | dict(largest_residual=residual) for row in rows]


def main():
    clock, heavy = Clock(), "--state-vectors" in sys.argv
    limits = five_errors(*COLUMNS)
    if heavy:
        fine, results = True, []
        for (state, U, flux), seed in SEEDS.items():
            samples = OpenLattice(Lx, Ly, flux, state).evolve(float(U), TIMES, 0.05, seed, threads=72)
            results += [analyze(state, U, flux, t, in_blocks(s)) for t, s in samples.items()]
    else:
        args = options(__doc__)
        settings = dict(threads=4, chains=32, burn_in=400, keep=3200, stride=5, seed=11)
        jobs = list(itertools.product(STATES, ("0", "pi"), TIMES))
        if not args.all:
            jobs = [job for job in jobs if job[0] == "main" and job[-1] == 1.0]
        results, deviations = [], []
        for state, flux, t in jobs:
            lattice = OpenLattice(Lx, Ly, flux, state)
            samples = lattice.sample_free(t, **settings)
            results.append(analyze(state, 0, flux, t, samples))
            deviations.append(lattice.deviation(t, samples, PAIRS["all_pairs"]))
        shipped = dict.fromkeys(tuple(r[k] for k in KEY) for r in tables.read("open_lattice_lines.csv"))
        jobs = [(*key, constraints) for constraints in PAIRS for key in shipped]
        if not args.all:
            chosen = [("main", 4, "0", 1.0, constraints) for constraints in PAIRS]
            jobs = [job for job in jobs if job in (*chosen, ("main", 8, "0", 1.0, "all_neighbours"))]
        rows = flat(parallel(random_lines, jobs, args.workers))
        fine = compare("open_lattice_random.csv", rows, (*KEY, "constraints", "distance"), limits)
        fine &= agrees_with_exact(deviations)
    keep = heavy or args.all
    values, lines = (flat(r[k] for r in results) for k in range(2))
    names = value_names(Lx, Ly, PAIRS["all_pairs"])[::40]
    fine &= compare("local_values_open_lattice.csv", values, KEY, dict.fromkeys(names, 0.02), keep=keep)
    fine &= compare("open_lattice_lines.csv", lines, (*KEY, "distance"), limits, keep=keep)
    finish(fine, clock)


if __name__ == "__main__":
    main()
