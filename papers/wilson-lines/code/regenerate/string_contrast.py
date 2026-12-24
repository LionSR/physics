"""Neel state with two holes: data/string_contrast.csv, data/neel_lines.csv and data/bonds_on_path.csv.

Every number is an average over a window of five times, for example 0.3-0.5. Series:
  exact                  circuit of the experiment at U = 0, from Wick's theorem
  circuit                4 x 4, samples of the exact state vector of the same circuit
  small_steps            4 x 4, samples of a state vector evolved with time steps of 0.05
  raw                    hardware shots with the right particle numbers
  mitigated              4 x 4, the same shots reweighted with the constraints of the experiment
  random_paper           4 x 4, random model with the constraints of the experiment
  random_all_neighbours  4 x 4, random model with all neighbour correlations of `circuit`
  random_raw             random model with the raw densities and all raw neighbour correlations
  random_all_pairs       random model with the raw correlations of all pairs of modes
Errors of hardware data come from leaving out one of the 20 compiled circuits at one time.
Series raw, mitigated and random_all_pairs need the raw shots, see download.py.
"""

import itertools

import numpy as np

from common import Clock, compare, finish, flat, options, parallel
from hdlines import contrast, random_model, reweighting, state_vector, tables, zenodo
from hdlines.circuit import neel_orbitals, propagator
from hdlines.lattice import PARTICLES, LineEstimator, averages, constrained_pairs, features
from hdlines.path_bonds import PathBonds

WINDOWS = {
    "0.3-0.5": (0.3, 0.35, 0.4, 0.45, 0.5),
    "0.6-0.8": (0.6, 0.65, 0.7, 0.75, 0.8),
    "1.0-1.2": (1.0, 1.05, 1.1, 1.15, 1.2),
}
BLOCKS = 16


def contrast_rows(L, U, window, series, value, error=None):
    key = dict(size=L, U=U, window=window)
    return [
        key | dict(distance=M, series=series, value=value[k], error=None if error is None else error[k])
        for k, M in enumerate((2, 3, 4))
    ]


def line_rows(L, U, window, series, by_time):
    """`by_time` holds (line, errors) for every time."""
    lines, errors = map(np.array, zip(*by_time, strict=True))
    key = dict(size=L, U=U, window=window)
    return [
        key | dict(distance=k + 3, series=series, value=v, error=e)
        for k, (v, e) in enumerate(zip(lines.mean(0), (errors**2).sum(0) ** 0.5 / len(lines), strict=True))
    ]


def from_samples(L, U, window, series, samples):
    """Contrast and line of simulated samples, with errors from consecutive blocks."""
    pairs, estimator = contrast.Pairs(L), LineEstimator(L)
    totals, reduced = zip(
        *[contrast.leave_one_out([contrast.sums(b, pairs) for b in np.array_split(s, BLOCKS)]) for s in samples],
        strict=True,
    )
    rows = contrast_rows(L, U, window, series, *contrast.contrast_with_error(totals, reduced, pairs))
    by_block = [np.array([estimator(b) for b in np.array_split(s, BLOCKS)]) for s in samples]
    return rows, line_rows(L, U, window, series, [(b.mean(0), b.std(0, ddof=1) / BLOCKS**0.5) for b in by_block])


def exact(job):
    L, U, window, series = job
    pairs, (up, down) = contrast.Pairs(L), neel_orbitals(L)
    totals = []
    for t in WINDOWS[window]:
        orbitals = propagator(L, t)
        totals.append(contrast.product_state_sums(orbitals[:, up], orbitals[:, down], pairs))
    return contrast_rows(L, 0, window, series, contrast.contrast(totals, pairs)), [], []


def state_vector_samples(job):
    L, U, window, series = job
    step = 0.05 if series == "small_steps" else None
    samples = state_vector.neel_circuit(L, U, WINDOWS[window], step, threads=2)
    rows, lines = from_samples(L, U, window, series, list(samples.values()))
    on_path = []
    if series == "circuit":
        everything, estimator = np.concatenate(list(samples.values())), PathBonds(L)
        for M in (3, 4):
            value, error = estimator.with_error(everything, M)
            on_path.append(
                dict(
                    size=L,
                    U=U,
                    window=window,
                    distance=M,
                    on_path=value[0],
                    on_path_error=error[0],
                    away_from_path=value[1],
                    away_from_path_error=error[1],
                )
            )
    return rows, lines if series == "circuit" else [], on_path


def hardware(job):
    """Raw or reweighted shots."""
    L, U, window, series = job
    pairs, estimator, constraints = contrast.Pairs(L), LineEstimator(L), constrained_pairs(L)
    totals, reduced, lines = [], [], []
    for t in WINDOWS[window]:
        samples, circuit = zenodo.shots(zenodo.NEEL, L, "0", U, t)
        if series == "raw":
            total, without = contrast.leave_one_out([contrast.sums(samples[circuit == k], pairs) for k in range(20)])
        else:
            source = "exact" if U == 0 else "mitigated"
            target = tables.local_values(f"local_values_neel_{L}x{L}.csv", L, source=source)["0", U, t]
            free = np.arange(2 * L * L + len(constraints)) != 2 * L * L - 1
            F, target = features(samples, constraints)[:, free], target[: len(free)][free]
            per_shot, results = estimator.per_shot(samples), []
            for left_out in (None, *range(20)):
                keep = np.ones(len(samples), bool) if left_out is None else circuit != left_out
                weights = reweighting.newton(F[keep], target, 1e-3 if U else 1e-4)
                results.append((contrast.sums(samples[keep], pairs, weights * keep.sum()), weights @ per_shot[keep]))
            total, without = results[0][0], [s for s, _ in results[1:]]
            lines.append((results[0][1], contrast.jackknife_error([line for _, line in results[1:]])))
        totals.append(total)
        reduced.append(without)
    rows = contrast_rows(L, U, window, series, *contrast.contrast_with_error(totals, reduced, pairs))
    return rows, line_rows(L, U, window, series, lines) if lines else [], []


def random_samples(job):
    """Random models with local constraints. The seeds are those of the paper."""
    L, U, window, series = job
    source = {
        "random_paper": "exact" if U == 0 else "mitigated",
        "random_all_neighbours": "circuit",
        "random_raw": "raw",
    }[series]
    first, second = {"random_paper": (3, 9), "random_all_neighbours": (5, 11), "random_raw": (5, 8)}[series]
    pairs, drawn = constrained_pairs(L, series != "random_paper"), []
    for t in WINDOWS[window]:
        values = tables.local_values(f"local_values_neel_{L}x{L}.csv", L, source=source)["0", U, t][
            : 2 * L * L + len(pairs)
        ]
        target, seed = random_model.feasible(values, L * L, PARTICLES[L]), int(1000 * t)
        penalty = 1e-3 if series == "random_paper" and U else 1e-4
        parameters = random_model.fit(L * L, PARTICLES[L], pairs, target, penalty, first + seed + U)
        drawn.append(random_model.sample(L * L, PARTICLES[L], pairs, parameters, 200000, second + seed))
    rows, lines = from_samples(L, U, window, series, drawn)
    if series == "random_all_neighbours":
        return [], lines, []
    return rows, lines if series == "random_paper" else [], []


def all_pairs(job):
    """Random model that has the raw correlations of every pair of modes."""
    L, U, window, series = job
    pairs, drawn = np.array(list(itertools.combinations(range(2 * L * L), 2)), np.int32), []
    for t in WINDOWS[window]:
        target = averages(zenodo.shots(zenodo.NEEL, L, "0", U, t)[0], pairs)
        drawn.append(random_model.samples_with_all_pairs(L * L, PARTICLES[L], pairs, target, int(100 * t)))
    return from_samples(L, U, window, series, drawn)[0], [], []


COMPUTE = dict(
    exact=exact,
    circuit=state_vector_samples,
    small_steps=state_vector_samples,
    raw=hardware,
    mitigated=hardware,
    random_paper=random_samples,
    random_all_neighbours=random_samples,
    random_raw=random_samples,
    random_all_pairs=all_pairs,
)


def compute(job):
    return COMPUTE[job[3]](job)


def main():
    args, clock = options(__doc__), Clock()
    first = "0.3-0.5"
    jobs = [(L, 0, w, "exact") for L in (4, 5, 6) for w in WINDOWS]
    if args.all:
        jobs += [
            (4, U, w, s)
            for U in (0, 4, 8)
            for w in WINDOWS
            for s in ("circuit", "small_steps", "mitigated", "random_paper", "random_all_neighbours")
        ]
        jobs += [(L, 0, w, "raw") for L in (4, 5, 6) for w in WINDOWS]
        jobs += [(L, 0, first, "random_raw") for L in (4, 5, 6)] + [(L, 0, first, "random_all_pairs") for L in (4, 5)]
    else:
        jobs += [
            (4, 0, first, "raw"),
            (5, 0, first, "raw"),
            (6, 0, first, "raw"),
            (4, 0, first, "mitigated"),
            (4, 0, first, "random_paper"),
        ]
    contrasts, lines, on_path = map(flat, zip(*parallel(compute, jobs, args.workers), strict=True))
    key = ("size", "U", "window", "distance", "series")

    def three_errors(row):
        return 1e-6 if row["error"] is None else 3 * row["error"]

    fine = compare("string_contrast.csv", contrasts, key, {"value": three_errors})
    fine &= compare("neel_lines.csv", lines, key, {"value": three_errors})
    if on_path:
        fine &= compare("bonds_on_path.csv", on_path, key[:-1], {"on_path": 0.002, "away_from_path": 0.002})
    finish(fine, clock)


if __name__ == "__main__":
    main()
