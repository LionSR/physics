"""The lines of the paper from data/, and the few operations that the tables and the text use."""

import numpy as np

import common  # noqa: F401  (sets the path)
from hdlines import tables
from hdlines.lattice import LATEST, relative_rms

SETS = [(L, flux) for L in (5, 6) for flux in ("0", "pi")]
NAMES = {
    (5, "0"): r"$5\times5$, no flux",
    (5, "pi"): r"$5\times5$, flux $\pi$",
    (6, "0"): r"$6\times6$, no flux",
    (6, "pi"): r"$6\times6$, flux $\pi$",
}

# Every entry is {(size, flux, U, time): line at the distances 3, 4, ..., 2 size - 2}.
published, lower, upper = (
    tables.lines("published_lines.csv", c, series="mitigated") for c in ("value", "lower", "upper")
)
published_raw = tables.lines("published_lines.csv", series="raw")
tensor = tables.lines("published_lines.csv", series="tensor_network")
random = {
    s: tables.lines("random_lines.csv", series=s) for s in ("paper", "all_neighbours", "tensor_network", "on_site")
}
second_run = tables.lines(
    "random_lines.csv", series="paper_second_run"
)  # independent implementation of random["paper"]
exact = {s: tables.lines("exact_lines.csv", series=s) for s in ("circuit", "continuous")}
exact_error = {s: tables.lines("exact_lines.csv", "error", series=s) for s in ("circuit", "continuous")}
measured = {s: tables.lines("measured_lines.csv", series=s) for s in ("raw", "paper", "all")}


def join(lines, L, flux, U, times):
    return np.concatenate([lines[L, flux, U, t] for t in times])


def deviation(lines, reference, L, flux, U, times):
    """Relative rms deviation over all distances and the given times."""
    return relative_rms(join(lines, L, flux, U, times), join(reference, L, flux, U, times))


def share_in_band(lines, sets, times):
    """Fraction of points inside the published 68% band, for all (size, flux, U) in `sets` together."""
    value, low, high, line = (
        np.concatenate([join(x, *s, times) for s in sets]) for x in (published, lower, upper, lines)
    )
    return float((np.abs(line - value) <= (high - low) / 2 + 1e-9).mean())


def summed(lines, L, flux, U, times=LATEST):
    """Sum over the distances, averaged over times."""
    return float(np.mean([lines[L, flux, U, t].sum() for t in times]))


def time_average(rows, column, error, window):
    """Mean of a column over the rows with times in the window, and its error."""
    rows = [r for r in rows if window[0] <= r["time"] <= window[1]]
    errors = [r[error] or 0 for r in rows]
    return float(np.mean([r[column] for r in rows])), float(np.linalg.norm(errors)) / len(rows)


def ion_line(U, series, distance, window=(1, 2)):
    """Line of the trapped-ion experiment and its error."""
    rows = tables.read("trapped_ion_lines.csv", U=U, series=series, distance=distance)
    return time_average(rows, "value", "error", window)


def open_line(U, flux, column="line", constraints=None, window=(0.6, 1.2), state="main"):
    """Line on the open 5 x 4 lattice at the distances 3 to 7, and its errors.

    `column` is `line` (a sample without a pair counts as zero), `per_pair` or `pairs`. With `constraints` it belongs
    to the random configurations that share these local averages. `state` names the arrangement of the holes and
    singlets at the start.
    """
    name, choice = (
        ("open_lattice_lines.csv", {})
        if constraints is None
        else ("open_lattice_random.csv", dict(constraints=constraints))
    )
    rows = tables.read(name, state=state, U=U, flux=flux, **choice)
    parts = [[r for r in rows if r["distance"] == M] for M in range(3, 8)]
    return np.array([time_average(part, column, f"{column}_error", window) for part in parts]).T


CLUSTERS = tuple(dict.fromkeys(r["shape"] for r in tables.read("cluster_lines.csv")))
LARGER = tuple(dict.fromkeys(r["shape"] for r in tables.read("cluster_lines.csv", distance=4)))


def cluster_line(U, shape, distance, column="line", window=(1, 2), constraints=None):
    """Line of a 20-site cluster and its error, mixed to one initial pair per 28 sites.

    With `constraints` it is the line of the random configurations that share these local averages. A sample without a
    pair counts as zero.
    """
    name, choice = ("cluster_random.csv", dict(constraints=constraints)) if constraints else ("cluster_lines.csv", {})
    parts = [
        time_average(
            tables.read(name, U=U, shape=shape, distance=distance, initial_pair=with_pair, **choice),
            column,
            f"{column}_error",
            window,
        )
        for with_pair in (1, 0)
    ]
    value, error = np.array(parts).T
    weights = np.array([20, 8]) / 28
    return float(weights @ value), float(np.linalg.norm(weights * error))


def cluster_line_with_pair(U, shape, distance, window=(1, 2), constraints=None):
    """The same line averaged over the samples that contain a pair at this distance."""
    (line, line_error), (share, share_error) = (
        cluster_line(U, shape, distance, column, window, constraints) for column in ("line", "samples_with_pair")
    )
    return line / share, abs(line / share) * float(np.hypot(line_error / line, share_error / share))
