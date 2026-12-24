"""Lines of the measured shots with errors, for the 72-qubit experiment. Writes five tables.

Needs the raw shots, see download.py. Only shots with the right particle numbers are used.

measured_lines.csv, for 0.25 <= t <= 1.2, has the series
  raw    plain average over the shots
  paper  reweighted with the constraints of the 72-qubit experiment
  all    reweighted with neighbours of opposite spin added to the constraints
  paper_mitigated, all_mitigated   the same at U = 0 and late times with mitigated constraint values
The constraint values are the published exact ones at U = 0 and the mitigated ones otherwise. The last two
series test at U = 0 how well mitigated values serve as constraints. They use the penalty of U > 0.
The 200,000 shots of a time point come from 20 compiled circuits with 10,000 shots each. Errors
are delete-one jackknife errors with whole circuits as units; the weights are solved again for
every circuit that is left out.

line_sums.csv holds the same lines summed over the distances, with the error of the sum.
excess.csv compares series `paper` with the random model that has the same constraints, averaged
over an early and a late window. The shipped table comes from a second, independent
implementation of the same analysis, so the comparison with this script checks both.
bond_count.csv holds averages over all pairs on 6 x 6 sites at t = 1.2, for Fig. 1b.
first_times.csv holds plain averages at the times 0.05 to 0.2 for circuits with 1, 2 and 3 Trotter
steps, since the published curves use fewer steps there (Supplementary Note 8).
"""

import itertools

import numpy as np

from common import Clock, compare, finish, flat, options, parallel
from hdlines import random_model, reweighting, tables, zenodo
from hdlines.contrast import jackknife_error
from hdlines.lattice import ALL_TIMES, EARLY, LATE, PARTICLES, LineEstimator, constrained_pairs, features

KEY = ("size", "flux", "U", "time", "series")
CIRCUITS = range(20)


def reweighted(samples, circuit, L, values, penalty):
    """Line for all shots and with each circuit left out, largest residual, effective number of shots."""
    N, pairs = L * L, constrained_pairs(L, len(values) > 3 * L * L + 4 * L * (L - 1))
    target = random_model.feasible(values, N, PARTICLES[L])
    free = np.arange(len(target)) != 2 * N - 1  # one <Z> follows from the particle numbers
    F, target, per_shot = (
        features(samples, pairs)[:, free],
        target[free],
        LineEstimator(L).per_shot(samples).astype(float),
    )
    weights, start = reweighting.lbfgs(F, target, (1.0, 0.1, 0.01, 1e-3, penalty))
    quality, lines = reweighting.quality(weights, F - target), [weights @ per_shot]
    for k in CIRCUITS:
        keep = circuit != k
        lines.append(reweighting.lbfgs(F[keep], target, (penalty,), start=start)[0] @ per_shot[keep])
    return np.array(lines), *quality


def measured(job):
    """Rows of one line, and its sum over the distances with the error of the sum."""
    L, flux, U, t, series = job
    samples, circuit = zenodo.shots(zenodo.SINGLETS, L, flux, U, t)
    if series == "raw":
        per_shot = LineEstimator(L).per_shot(samples).astype(float)
        lines = np.array([per_shot.mean(0)] + [per_shot[circuit != k].mean(0) for k in CIRCUITS])
        residual, effective = None, len(samples)
    else:
        exact = U == 0 and not series.endswith("_mitigated")
        source = "exact" if exact else "mitigated"
        values = tables.local_values(f"local_values_{L}x{L}.csv", L, source=source)[flux, U, t]
        values = values if series.startswith("all") else values[: 3 * L * L + 4 * L * (L - 1)]
        lines, residual, effective = reweighted(samples, circuit, L, values, 1e-4 if exact else 1e-3)
    total = dict(
        size=L, flux=flux, U=U, time=t, series=series, line_sum=lines[0].sum(), error=jackknife_error(lines[1:].sum(1))
    )
    return tables.line_rows(
        L,
        flux,
        U,
        t,
        series,
        lines[0],
        error=jackknife_error(lines[1:]),
        largest_residual=residual,
        effective_shots=round(effective),
    ), total


def excess(rows, sums):
    """Mean excess over the random model, summed over the distances, in units of the random model."""
    model = tables.lines("random_lines.csv", series="paper_second_run")
    model_error = tables.lines("random_lines.csv", "error", series="paper_second_run")
    fits, out = {tuple(r[k] for k in KEY): r for r in rows}, []
    for L, U, flux in itertools.product((5, 6), (0, 4, 8), ("0", "pi")):
        for window, times in (("early", EARLY), ("late", LATE)):
            chosen = [
                s
                for s in sums
                if (s["size"], s["flux"], s["U"], s["series"]) == (L, flux, U, "paper")
                and s["time"] in times
                and (L, flux, U, s["time"]) in model
            ]
            random = np.array([model[L, flux, U, s["time"]].sum() for s in chosen])
            random_error = [model_error[L, flux, U, s["time"]].sum() for s in chosen]
            difference = np.array([s["line_sum"] for s in chosen]) - random
            error = np.hypot([s["error"] for s in chosen], random_error)
            quality = [fits[tuple(s[k] for k in KEY)] for s in chosen]
            out.append(
                dict(
                    size=L,
                    flux=flux,
                    U=U,
                    window=window,
                    times=len(chosen),
                    mean_excess=difference.mean() / random.mean(),
                    error=(error @ error) ** 0.5 / len(error) / random.mean(),
                    chi2=((difference / error) ** 2).sum(),
                    largest_residual=max(q["largest_residual"] for q in quality),
                    smallest_effective=min(q["effective_shots"] for q in quality),
                )
            )
    return out


def bond_count(U):
    """Line divided by M - 2 for all pairs at t = 1.2 on 6 x 6 sites, and its mean over 3 <= M <= 9."""
    estimator = LineEstimator(6)
    samples, circuit = zenodo.shots(zenodo.SINGLETS, 6, "0", U, 1.2)
    line, pairs = estimator.sums(samples)

    def per_bond(keep):
        v = line[keep].sum(0, dtype=float) / pairs[keep].sum(0) / (estimator.distances - 2)
        return np.append(v, v[:-1].mean())

    value = per_bond(circuit >= 0)
    error = jackknife_error([per_bond(circuit != k) for k in CIRCUITS])
    shared = dict(mean_3_to_9=value[-1], mean_error=error[-1], bonds_with_two_spins=estimator.spins_on_bonds(samples))
    return [
        dict(U=U, distance=int(M), line_per_bond=v, error=e, pairs=int(n)) | shared
        for M, v, e, n in zip(estimator.distances, value, error, pairs.sum(0), strict=False)
    ]


def first_times(job):
    """Plain averages at the first four times, for circuits with one, two or three Trotter steps."""
    L, flux, U, steps = job
    estimator, out = LineEstimator(L), []
    for t in (0.05, 0.1, 0.15, 0.2):
        samples, _ = zenodo.shots(zenodo.SINGLETS, L, flux, U, t, steps)
        out += [dict(steps=steps) | r for r in tables.line_rows(L, flux, U, t, "raw", estimator(samples))]
    return out


def main():
    args, clock = options(__doc__), Clock()
    states = [(L, flux, U) for L in (5, 6) for flux in ("0", "pi") for U in (0, 4, 8)]
    if args.all:
        jobs = [(*s, t, series) for s in states for t in ALL_TIMES for series in ("raw", "paper", "all")]
        free = [s for s in states if s[2] == 0]
        jobs += [(*s, t, series) for s in free for t in LATE for series in ("paper_mitigated", "all_mitigated")]
    else:
        jobs = [
            (5, "pi", 0, 0.8, "raw"),
            (6, "0", 4, 1.2, "paper"),
            (6, "pi", 0, 0.7, "paper"),
            (5, "0", 0, 0.9, "all"),
        ]
    results = parallel(measured, jobs, args.workers)
    rows = flat(r for r, _ in results)
    fine = compare(
        "measured_lines.csv",
        rows,
        (*KEY, "distance"),
        {"value": lambda r: 0.1 * r["error"], "error": lambda r: 0.1 * r["error"]},
    )
    sums = [total for _, total in results]
    fine &= compare(
        "line_sums.csv", sums, KEY, {"line_sum": lambda r: 0.1 * r["error"], "error": lambda r: 0.1 * r["error"]}
    )
    if args.all:
        fine &= compare(
            "excess.csv",
            excess(rows, sums),
            ("size", "flux", "U", "window"),
            {"mean_excess": lambda r: 0.4 * r["error"], "error": lambda r: 0.1 * r["error"]},
            4,
        )
    fine &= compare(
        "bond_count.csv",
        flat(parallel(bond_count, (0, 4, 8), args.workers)),
        ("U", "distance"),
        {"line_per_bond": 2e-6, "error": 2e-6, "mean_3_to_9": 2e-6, "bonds_with_two_spins": 2e-6},
    )
    jobs = [(*s, 3) for s in states] + [(5, "0", 0, 1), (5, "0", 0, 2)]
    fine &= compare(
        "first_times.csv", flat(parallel(first_times, jobs, args.workers)), ("steps", *KEY, "distance"), {"value": 2e-6}
    )
    finish(fine, clock)


if __name__ == "__main__":
    main()
