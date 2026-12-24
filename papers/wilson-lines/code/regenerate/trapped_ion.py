"""The trapped-ion experiment on 7 x 4 sites. Writes three tables.

trapped_ion_lines.csv holds lines at distances 3, 4 and 5. Series:
  device, tensor_network     published values
  device_from_shots          our average of the published shots
  exact_continuous           exact samples at U = 0 in continuous time (seeds of the paper)
  exact_circuit              the same for the four Trotter steps of the experiment, two independent runs
A sample without a pair at a distance counts as zero, as in the published values.

trapped_ion_shuffled.csv compares lines of samples with lines of the same samples after shuffling,
averaged over windows of time. The sites of every sample are put in random order, and both spins of a
site move together. This keeps the numbers of holons, doublons and spins of a sample and removes every
relation between their positions. The source is `device` for the published shots and `exact_circuit` for
the exact samples. The selection `right_numbers` keeps the shots that still have 14 up and 14 down
electrons, the numbers that the circuit conserves. Hardware errors have changed them in four of five shots.
trapped_ion_loops.csv does the same for the closed loops.

The published data need the downloaded files, see download.py. The environment variable MAX_THREADS
limits the number of cores for the exact samples.
"""

from math import comb

import numpy as np

from common import Clock, agrees_with_exact, compare, finish, flat, options, parallel
from hdlines import zenodo
from hdlines.dimers import mean_and_error
from hdlines.torus import Torus, TorusLines, closed_loops, shuffle_sites

TIMES = tuple(round(0.1 * k, 1) for k in range(1, 21))
DISTANCES = (3, 4, 5)
LOOPS = [(14, 10), *[(16, area) for area in range(7, 16)], (18, 10), (20, 10), (22, 10)]  # perimeter and area
WINDOWS = ((0.1, 0.3), (0.4, 0.9), (1.0, 2.0), (1.5, 2.0))  # the last two are those of the published figure
PUBLISHED = {"device": ("raw", "Raw"), "tensor_network": ("TDVP", "TDVP chi=2048"), "mitigated": ("TMPS", "TMPS")}


def experiment():
    return Torus(7, 4, doublon=(3, 2))


def rows_of(U, t, series, values, errors):
    return [
        dict(U=U, time=t, distance=M, series=series, value=value, error=error)
        for M, value, error in zip(DISTANCES, values, errors, strict=True)
    ]


def lines_of_shots(samples, repeats, seed):
    """Line of every sample, and its average over random orders of the sites."""
    generator, estimator = np.random.default_rng(seed), TorusLines(experiment(), DISTANCES)
    shuffled = sum(estimator.per_shot(shuffle_sites(samples, generator)) for _ in range(repeats)) / repeats
    return estimator.per_shot(samples), shuffled


def loops_of_shots(samples):
    """For every sample and shape: share of the loops that meet no doublon, and its average over all orders of the sites.

    If D doublons are on random sites, the p sites of a loop hold none of them with probability
    binom(28 - D, p) / binom(28, p), whatever the area.
    """
    doublons, N = samples.prod(1), samples.shape[-1]
    occupied, free = doublons @ (1 << np.arange(N)), []
    for sites in closed_loops(7, 4, LOOPS).values():
        free.append(sum(occupied & loop == 0 for loop in (1 << sites).sum(1)) / len(sites))
    by_number = np.array([[comb(N - D, p) / comb(N, p) for p, _ in LOOPS] for D in range(N + 1)])
    return np.stack(free, 1), by_number[doublons.sum(1)]


def exact(job):
    """The runs of the paper: 140 chains with 500 samples each, and twice as many chains for the circuit."""
    t, series = job
    torus = experiment()
    propagator = torus.propagator(t) if series == "exact_continuous" else torus.experiment_circuit(t)
    settings = dict(threads=14, chains=10, burn_in=4000, keep=500, stride=20)
    seeds = (7,) if series == "exact_continuous" else (7, 8)
    samples = np.concatenate([torus.sample(propagator, **settings, seed=s) for s in seeds])
    return *analyze_exact(t, series, samples), torus.deviation(propagator, samples)


def analyze_exact(t, series, samples):
    """Rows of the first table, and the averages of every chain for the other two tables."""
    chains, keep, *shape = samples.shape
    samples = samples.reshape(chains * keep, *shape)
    pairs = lines_of_shots(samples, 10, round(10 * t)), loops_of_shots(samples)
    lines, loops = ([v.reshape(chains, keep, -1).mean(1) for v in pair] for pair in pairs)
    return rows_of(0, t, series, *mean_and_error(lines[0])), lines, loops


def published(U):
    """The released values: rows of the first table, and {series: {(time, perimeter, area): loop and its error}}."""
    file, lines, loops = zenodo.path("56_qubits", "fermionic_dynamics", f"U_{U}", "exp_vals.h5"), [], {}
    for series, (key, method) in PUBLISHED.items():
        c = zenodo.table(file, key)
        time = np.round(c["ev_time"].astype(float), 2)
        chosen = np.flatnonzero((c["obs_type"] == "wilson_line") & (c["line_type"] == "hd") & (c["method"] == method))
        found = {(time[k], int(c["manhattan_distance"][k])): (c["obs_val"][k], c["obs_err"][k]) for k in chosen}
        for t in TIMES if found else ():
            lines += rows_of(U, t, series, *zip(*[found[t, M] for M in DISTANCES], strict=True))
        chosen = np.flatnonzero((c["obs_type"] == "wilson_loop") & (c["method"] == method))
        shapes = [(time[k], int(c["perimeter"][k]), int(c["area"][k])) for k in chosen]
        loops[series] = {shape: (c["obs_val"][k], c["obs_err"][k]) for shape, k in zip(shapes, chosen, strict=True)}
    return lines, loops


def device(U):
    """Rows of the three tables that need the published data at one interaction."""
    torus, (lines, loops), shots = experiment(), published(U), {}
    file = zenodo.path("56_qubits", "fermionic_dynamics", f"U_{U}", "shots.h5")
    for t in TIMES:
        samples = zenodo.read_shots(file, t, torus.site)
        shots[t] = lines_of_shots(samples, 4000, 100 * U + round(10 * t)), loops_of_shots(samples)
        shots[t] += ((samples.sum(-1) == torus.n_sites // 2).all(-1),)
        lines += rows_of(U, t, "device_from_shots", *mean_and_error(shots[t][0][0]))
    shuffled, loop_rows = [], []
    for selection in ("all", "right_numbers"):
        kept = {t: right | (selection == "all") for t, (*_, right) in shots.items()}
        by_time = [{t: [v[kept[t]] for v in s[k]] for t, s in shots.items()} for k in (0, 1)]
        shuffled += line_table(U, "device", selection, by_time[0])
        loop_rows += loop_table(U, "device", selection, by_time[1], loops if selection == "all" else None)
    return lines, shuffled, loop_rows


def average(parts):
    """Mean over all units, and its covariance from the scatter between the units of each time.

    `parts` holds an array (units, columns) for every time. A unit is one shot or one Markov chain.
    """
    covariance = sum(len(part) * np.cov(part, rowvar=False) for part in parts) / sum(map(len, parts)) ** 2
    return np.concatenate(parts).mean(0), covariance


def windows(U, source, selection, by_time):
    """For every window of time: key columns, averages before and after shuffling, and chi^2 of the difference.

    `by_time` holds the values of every unit before and after shuffling.
    """
    for first, last in WINDOWS:
        if first < min(by_time):
            continue
        before, after = zip(*[v for t, v in by_time.items() if first <= t <= last], strict=True)
        difference = [a - b for a, b in zip(before, after, strict=True)]
        columns = {}
        for name, parts in (("value", before), ("shuffled", after), ("difference", difference)):
            mean, covariance = average(parts)
            columns |= {name: mean, f"{name}_error": np.diag(covariance) ** 0.5}
        key = dict(U=U, source=source, selection=selection, first_time=first, last_time=last)
        yield key | dict(units=sum(map(len, before))), columns, mean @ np.linalg.solve(covariance, mean)


def line_table(U, source, selection, by_time):
    """Lines before and after shuffling. `chi2` tests the three distances together."""
    return [
        key | dict(distance=M) | {name: v[k] for name, v in columns.items()} | dict(chi2=chi2)
        for key, columns, chi2 in windows(U, source, selection, by_time)
        for k, M in enumerate(DISTANCES)
    ]


def loop_table(U, source, selection, by_time, loops=None):
    """Closed loops: the probability that no site of a loop holds a doublon, averaged over all loops of one shape.

    The published mitigation applies one linear map to the raw loops of each shape at all times. We read its
    factor and offset off the published values `loops` and apply it to the shuffled loops as well.
    `mitigated_error` combines the released errors of the single times as if they were independent.
    """
    torus, rows = experiment(), []
    crossing = [(sites == torus.doublon).any(1).mean() for sites in closed_loops(torus.Lx, torus.Ly, LOOPS).values()]
    names = "published", "tensor_network", "mitigated", "mitigated_error"
    names += "shuffled_mitigated", "factor", "offset", "largest_residual"
    for key, columns, _ in windows(U, source, selection, by_time):
        for k, (p, area) in enumerate(LOOPS):
            row = key | dict(perimeter=p, area=area) | {name: v[k] for name, v in columns.items()}
            row |= dict.fromkeys(names) | dict(through_doublon=crossing[k])
            if loops:
                raw, network, mitigated = (np.array([v[t, p, area] for t in TIMES], float).T for v in loops.values())
                (raw, _), (network, _), (mitigated, error) = raw, network, mitigated
                inside = np.array([key["first_time"] <= t <= key["last_time"] for t in TIMES])
                factor, offset = np.polyfit(raw, mitigated, 1)
                row |= dict(published=raw[inside].mean(), tensor_network=network[inside].mean())
                row |= dict(
                    mitigated=mitigated[inside].mean(), mitigated_error=np.linalg.norm(error[inside]) / inside.sum()
                )
                row |= dict(shuffled_mitigated=factor * row["shuffled"] + offset, factor=factor, offset=offset)
                row["largest_residual"] = np.abs(factor * raw + offset - mitigated).max()
            rows.append(row)
    return rows


def main():
    args, clock = options(__doc__), Clock()
    if args.all:  # stop now if the published data are missing, and not after hours of sampling
        for U in (0, 4):
            for name in ("exp_vals.h5", "shots.h5"):
                zenodo.path("56_qubits", "fermionic_dynamics", f"U_{U}", name)
    times = TIMES if args.all else (1.3,)
    jobs = [(t, s) for s in ("exact_continuous", "exact_circuit") for t in times if s == "exact_continuous" or t >= 0.6]
    results = {job: exact(job) for job in jobs}
    lines, fine = flat(rows for rows, *_ in results.values()), agrees_with_exact([v[-1] for v in results.values()])
    if args.all:
        circuit = [{t: v[k] for (t, s), v in results.items() if s == "exact_circuit"} for k in (1, 2)]
        shuffled = line_table(0, "exact_circuit", "all", circuit[0])
        loops = loop_table(0, "exact_circuit", "all", circuit[1])
        parts = zip(*parallel(device, (0, 4), args.workers), strict=True)
        more_lines, more_shuffled, more_loops = map(flat, parts)
        lines, shuffled, loops = lines + more_lines, shuffled + more_shuffled, loops + more_loops
        limits, key = dict.fromkeys(("value", "shuffled"), half_an_error), ("U", "source", "selection", "first_time")
        fine &= compare("trapped_ion_shuffled.csv", shuffled, (*key, "distance"), limits)
        fine &= compare("trapped_ion_loops.csv", loops, (*key, "perimeter", "area"), limits)
    key = ("U", "time", "distance", "series")
    fine &= compare("trapped_ion_lines.csv", lines, key, {"value": lambda r: 3 * r["error"], "error": 0.002})
    finish(fine, clock)


def half_an_error(row):
    return 0.5 * row["difference_error"]


if __name__ == "__main__":
    main()
