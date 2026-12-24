"""Does the raw line exceed a random model with the raw local values? data/raw_excess.csv.

No reweighting is involved. The random model gets the averages of the raw shots themselves as
constraints (densities, equal-spin neighbours, on-site correlations; 6 x 6 sites, U = 0 and 4,
late times). Both lines are summed over the distances.

The constraint values fluctuate together with the raw line. The random model gives the
derivative of its line with respect to the constraint values, and the error counts only the
fluctuations of the raw line that this derivative does not explain. The 20 compiled
circuits are the units of the error. Needs the raw shots, see download.py. One point takes
about 20 seconds.
"""

import numpy as np

from common import Clock, compare, finish, options, parallel
from hdlines import random_model, zenodo
from hdlines.contrast import jackknife_error
from hdlines.lattice import LATE, PARTICLES, LineEstimator, constrained_pairs, features

SCHEDULE = (20000,) * 5 + (60000,) * 4


def job(key):
    L, flux, U, t = key
    N, pairs, estimator, seed = L * L, constrained_pairs(L), LineEstimator(L), int(1000 * t)
    shots, circuit = zenodo.shots(zenodo.SINGLETS, L, flux, U, t)
    observables = features(shots, pairs)
    target = observables.mean(0)
    parameters = random_model.fit(N, PARTICLES[L], pairs, target, 1e-4, 3 + seed + U, SCHEDULE)
    samples = random_model.sample(N, PARTICLES[L], pairs, parameters, 120000, 5 + seed)

    F, line = features(samples, pairs), estimator.per_shot(samples).sum(1).astype(float)
    mean, free = F.mean(0), np.arange(F.shape[1]) != 2 * N - 1  # one density follows from the others
    F = (F - mean)[:, free]
    derivative = np.linalg.solve(F.T @ F / len(F) + 1e-9 * np.eye(F.shape[1]), F.T @ (line - line.mean()) / len(F))

    raw = estimator.per_shot(shots).sum(1).astype(float)
    unexplained = raw - (observables - target)[:, free] @ derivative
    error = jackknife_error([unexplained[circuit != k].mean() for k in range(20)])
    return dict(
        size=L,
        flux=flux,
        U=U,
        time=t,
        shots=len(shots),
        raw_line_sum=raw.mean(),
        random_line_sum=line.mean(),
        error=error,
        error_shots=unexplained.std(ddof=1) / len(raw) ** 0.5,
        largest_residual=np.abs(mean - target).max(),
    )


def main():
    args, clock = options(__doc__), Clock()
    jobs = [(6, flux, U, t) for flux in ("0", "pi") for U in (0, 4) for t in LATE]
    rows = parallel(job, jobs if args.all else [(6, "0", 0, 0.8), (6, "pi", 4, 1.1)], args.workers)
    finish(
        compare(
            "raw_excess.csv",
            rows,
            ("size", "flux", "U", "time"),
            {"raw_line_sum": 2e-6, "random_line_sum": 0.002, "error": lambda r: 0.1 * r["error"]},
        ),
        clock,
    )


if __name__ == "__main__":
    main()
