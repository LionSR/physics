"""Lines of the random model: data/random_lines.csv and data/random_fits.csv.

Input: data/local_values_5x5.csv and _6x6.csv. No raw shots are needed. Series:
  paper             constraints of the 72-qubit experiment, published exact or mitigated values
  all_neighbours    the same values, with neighbours of opposite spin added
  tensor_network    all neighbours, with the values of the published tensor-network state
  on_site           a control without any neighbour constraint (6 x 6, U = 0 and 4, late times)
  paper_second_run  the model of series `paper` from a second, independent implementation, with
                    statistical errors. It is the reference of data/excess.csv and of the
                    comparison with the published bands. This script does not recompute it.
One model takes 20 to 50 seconds on one core, the whole table about seven core hours. Without options
the script repeats seven models, among them the four behind the main result (6 x 6, U = 0 and 4) at t = 0.9.
It also prints how far the new lines are from the published ones, as in Supplementary Table 1.
"""

import time

import numpy as np

from common import Clock, compare, finish, options, parallel
from hdlines import random_model, tables
from hdlines.lattice import ALL_TIMES, LATE, PARTICLES, LineEstimator, constrained_pairs, features, relative_rms

SERIES = ("paper", "all_neighbours", "tensor_network")


def values(L, flux, U, t, source):
    return tables.local_values(f"local_values_{L}x{L}.csv", L, source=source)[flux, U, t]


def job(key):
    L, flux, U, t, series = key
    start, opposite = time.time(), series != "paper"
    published = "exact" if U == 0 else "mitigated"
    target = values(L, flux, U, t, "tensor_network" if series == "tensor_network" else published)
    if not opposite:
        target = target[: -4 * L * (L - 1)]
    seed = int(1000 * t)
    if series == "on_site":
        line, largest, rms = on_site(L, target, seed)
    else:
        line, largest, rms = random_model.line(L, target, opposite, 1e-4 if U == 0 else 1e-3, 1 + seed + U, 77 + seed)
    return (
        tables.line_rows(L, flux, U, t, series, line, error=None),
        dict(
            size=L,
            flux=flux,
            U=U,
            time=t,
            series=series,
            largest_residual=largest,
            rms_residual=rms,
            seconds=round(time.time() - start, 1),
        ),
    )


def on_site(L, values, seed):
    """The model with densities and on-site correlations only."""
    N = L * L
    pairs = np.array([(i, i + N) for i in range(N)], np.int32)
    chosen = constrained_pairs(L, True)[:, 1] - constrained_pairs(L, True)[:, 0] == N
    target = np.concatenate([values[: 2 * N], values[2 * N :][chosen]])
    for spin, n in enumerate(PARTICLES[L]):
        target[spin * N : (spin + 1) * N] += (N - 2 * n - target[spin * N : (spin + 1) * N].sum()) / N
    schedule = (20000,) * 8 + (60000,) * 4
    parameters = random_model.fit(N, PARTICLES[L], pairs, target, 1e-4, 3 + seed, schedule)
    samples = random_model.sample(N, PARTICLES[L], pairs, parameters, 100000, 5)
    deviation = features(samples, pairs).mean(0) - target
    return LineEstimator(L)(samples), float(np.abs(deviation).max()), float((deviation**2).mean() ** 0.5)


def print_deviations(rows):
    """Relative rms deviation of the new lines of series `paper` from the published lines, at the late times in `rows`."""
    published, new = tables.lines("published_lines.csv", series="mitigated"), {}
    for r in rows:
        if r["series"] == "paper" and r["time"] in LATE:
            new.setdefault((r["size"], r["flux"], r["U"]), {}).setdefault(r["time"], []).append(r["value"])
    for (L, flux, U), by_time in new.items():
        deviation = relative_rms(list(by_time.values()), [published[L, flux, U, t] for t in by_time])
        times = f"t = {min(by_time)}" + (f" to {max(by_time)}" if len(by_time) > 1 else "")
        print(f"{L}x{L}, flux {flux}, U = {U}, {times}: {100 * deviation:.1f}% deviation from the published line")


def main():
    args, clock = options(__doc__), Clock()
    jobs = [
        (L, flux, U, t, s)
        for L in (5, 6)
        for flux in ("0", "pi")
        for U in (0, 4, 8)
        for s in SERIES
        for t in ALL_TIMES
        if (L, flux, U, s) != (6, "pi", 8, "tensor_network")
    ]
    jobs += [(6, flux, U, t, "on_site") for flux in ("0", "pi") for U in (0, 4) for t in LATE]
    if not args.all:
        jobs = [(6, flux, U, 0.9, "paper") for flux in ("0", "pi") for U in (0, 4)]
        jobs += [
            (5, "0", 0, 0.6, "paper"),
            (6, "pi", 0, 1.0, "all_neighbours"),
            (6, "0", 4, 0.7, "on_site"),
        ]
    lines, fits = zip(*parallel(job, jobs, args.workers), strict=True)
    key = ("size", "flux", "U", "time", "series")
    fine = compare("random_lines.csv", [r for rows in lines for r in rows], (*key, "distance"), {"value": 0.004})
    fine &= compare("random_fits.csv", list(fits), key, {"rms_residual": 0.002})
    print_deviations([r for rows in lines for r in rows])
    finish(fine, clock)


if __name__ == "__main__":
    main()
