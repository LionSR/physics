"""Exact lines at U = 0, data/exact_lines.csv and data/exact_runs.csv.

Series: `circuit` is the Trotter circuit of the experiment, `continuous` the evolution in
continuous time. No raw data are needed. Snapshots within a Markov chain are correlated, so
all errors come from the scatter between whole chains. The table of runs holds the seeds, the
line summed over the distances, the ratio of these errors to those of independent snapshots
(median over the distances), and two checks of the samples in units of the statistical
error: densities against the propagator, and two-point functions against the published
exact values.

The 5 x 5 lines take about ten minutes on four cores. One 6 x 6 line takes about half an
hour on one core, all 80 about 35 core hours. Without `--all` the script repeats one
complete 5 x 5 run and the first 16 of 144 chains of one 6 x 6 run.
"""

import numpy as np

from common import Clock, compare, finish, options, rms
from hdlines import tables
from hdlines.circuit import FLUX, propagator, singlet_occupation, z_values
from hdlines.dimers import mean_and_error, sample_singlet_state
from hdlines.lattice import LineEstimator, constrained_pairs, features

KEY = ("size", "flux", "U", "time", "series")


def draw(run, threads, chains):
    """Samples of one run, as an array (chains, samples, 2, sites)."""
    U = propagator(run["size"], run["time"], FLUX[run["flux"]], 3 if run["series"] == "circuit" else None)
    return sample_singlet_state(
        run["size"],
        U,
        threads=threads,
        chains=chains,
        seed=run["seed"],
        burn_in=run["burn_in"],
        keep=run["samples_per_chain"],
        stride=run["stride"],
    )


def analyze(run, samples):
    """Rows of the line, and the run with the two checks."""
    L, flux, t, series = run["size"], run["flux"], run["time"], run["series"]
    estimator, pairs = LineEstimator(L), constrained_pairs(L, opposite_spins=True)
    per_shot = np.array([estimator.per_shot(chain) for chain in samples], float)
    lines = per_shot.mean(1)
    (line, error), (total, total_error) = mean_and_error(lines), mean_and_error(lines.sum(1))
    snapshots = per_shot.reshape(-1, per_shot.shape[-1])
    independent = snapshots.std(0, ddof=1) / len(snapshots) ** 0.5
    means, errors = mean_and_error([features(chain, pairs).mean(0) for chain in samples])
    N = L * L
    U = propagator(L, t, FLUX[flux], 3 if series == "circuit" else None)
    z = (means[: 2 * N] - z_values(U, *singlet_occupation(L))) / errors[: 2 * N]
    run = dict(
        run,
        line_sum=total,
        line_sum_error=total_error,
        error_over_independent=np.median(error / independent),
        rms_z_density=rms(z),
        rms_z_two_point=None,
    )
    if series == "circuit":
        exact = tables.local_values(f"local_values_{L}x{L}.csv", L, source="exact")[flux, 0, t]
        run["rms_z_two_point"] = rms(((means - exact) / errors)[2 * N :])
    return tables.line_rows(L, flux, 0, t, series, line, error=error), run


def main():
    args, clock = options(__doc__), Clock()
    runs = tables.read("exact_runs.csv")
    if not args.all:
        runs = [
            r
            for r in runs
            if (r["size"], r["flux"], r["time"], r["series"]) in ((5, "pi", 0.9, "circuit"), (6, "0", 0.6, "circuit"))
        ]
    lines, checks, fine = [], [], True
    for run in runs:
        complete = args.all or run["size"] == 5
        chains = run["threads"] * run["chains_per_thread"] if complete else 16
        # The first threads give the same chains for any number of threads.
        samples = draw(run, chains // run["chains_per_thread"], run["chains_per_thread"])
        rows, run = analyze(run, samples)
        if not complete:
            # A part of the chains: compare with the complete run in units of the error.
            shipped = {r["distance"]: r for r in tables.read("exact_lines.csv", **{k: run[k] for k in KEY})}
            z = [(r["value"] - shipped[r["distance"]]["value"]) / r["error"] for r in rows]
            print(
                f"6 x 6, {chains} of 144 chains: difference from the complete run is {rms(z):.2f} standard errors (rms)"
            )
            fine &= rms(z) < 2.5
            continue
        lines += rows
        checks.append(run)
    fine &= compare("exact_lines.csv", lines, (*KEY, "distance"), {"value": lambda r: 3 * r["error"] + 1e-6})
    fine &= compare("exact_runs.csv", checks, KEY, {"line_sum": lambda r: 3 * r["line_sum_error"] + 1e-6})
    finish(fine, clock)


if __name__ == "__main__":
    main()
