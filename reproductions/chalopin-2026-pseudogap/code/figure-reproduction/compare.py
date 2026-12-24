r"""Spin correlations of the four calculations on twelve sites at the measured temperatures and dopings, and their deviations.

usage: compare.py [output folder]        default: generated/

For every calculation, temperature $T$ and particle number $N$ on the twelve
sites, `data/canonical.csv.gz` contains the logarithm of the weight $Z_N$ and the
two spin correlations. At doping $\delta$ the correlations are averages over $N$
with the weights $Z_Ne^{\mu N/T}$, where the chemical potential $\mu$ makes the
mean particle number $12(1+\delta)$. Temperature and doping are the published
ones of each data set. No other number of the experiment enters.
"""
import csv
import gzip
import sys
from functools import cache
from pathlib import Path

import numpy as np

from common import DATA, GENERATED, read

THEORIES = {
    "ed": "Exact, twelve sites",
    "exchange": "Spin-projected superpositions",
    "real20": "Real-time superpositions",
    "tdvp": "Single determinants",
}
"""Names of the theories in the tables and in the text."""
METHODS = ("tdvp", "real20", "exchange", "ed")
"""The same theories in the order of the tables."""
SITES = 12
DISTANCES = {1: "Axial neighbours", 2: "Diagonal neighbours"}
"""Squared distance and name of the two pairs of sites."""
TOLERANCE = 5e-12
"""Accuracy of the chemical potential, in units of the temperature."""


@cache
def traces():
    """Temperatures, and log Z_N and correlations with the axes theory, temperature, particle number (and distance)."""
    with gzip.open(DATA / "canonical.csv.gz", "rt", newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    temperatures = sorted({float(r["T"]) for r in rows})
    place = {T: k for k, T in enumerate(temperatures)}
    table = np.full((len(METHODS), len(place), 2 * SITES + 1, 3), np.nan)
    for r in rows:
        table[METHODS.index(r["method"]), place[float(r["T"])], int(r["particles"])] = [float(r[k]) for k in ("log_z", "c10", "c11")]
    if len(rows) != table[..., 0].size or not np.isfinite(table).all():
        raise ValueError("Every theory must have the same temperatures and all particle numbers.")
    return np.array(temperatures), table[..., 0], table[..., 1:]


def log_sum(a):
    top = a.max(-1, keepdims=True)
    return top[..., 0] + np.log(np.exp(a - top).sum(-1))


def average(log_z, values, particles):
    """Averages over the particle number N (second last axis of `values`) with a given mean, and the error of this mean.

    The chemical potential solves an equation for the logarithms of the contributions above and below the mean. The bisection
    has the steps and the tolerance of `gaussianx.observable.thermal.match_charge`, which made the tables in data/.
    """
    logs = log_z - log_z.max(-1, keepdims=True)
    excess = np.arange(logs.shape[-1]) - np.asarray(particles)[..., None]
    above, below, both = excess > 0, excess < 0, excess != 0
    terms = logs + np.log(np.where(both, np.abs(excess), 1))
    gap = np.where(above, excess, np.inf).min(-1) - np.where(below, excess, -np.inf).max(-1)
    spread = np.where(both, terms, -np.inf).max(-1) - np.where(both, terms, np.inf).min(-1)
    high = (spread + np.log(logs.shape[-1]) + 1) / gap
    low, field, done = -high, np.zeros_like(high), np.zeros(high.shape, bool)
    for _ in range(100):
        shifted = terms + field[..., None] * excess
        change = log_sum(np.where(above, shifted, -np.inf)) - log_sum(np.where(below, shifted, -np.inf))
        low, high = np.where(~done & (change < 0), field, low), np.where(~done & (change >= 0), field, high)
        field = np.where(done, field, low + 0.5 * (high - low))
        done |= (np.abs(high - low) < TOLERANCE) & (np.abs(change) < TOLERANCE)
        if done.all():
            break
    else:
        raise ArithmeticError("No chemical potential gives the measured density.")
    tilted = logs + field[..., None] * excess
    weight = np.exp(tilted - tilted.max(-1, keepdims=True))
    weight /= weight.sum(-1, keepdims=True)
    return np.einsum("...n,...nk->...k", weight, values), (weight * excess).sum(-1)


@cache
def at_doping(doping):
    """Temperatures, and for every theory the two correlations at all of them for one doping."""
    T, log_z, values = traces()
    found, _ = average(log_z, values, np.full(log_z.shape[:2], SITES * (1 + doping)))
    return T, dict(zip(METHODS, found))


def measured():
    """The 238 measured values at the two distances, in the order of the released table."""
    rows = [r for r in read("measurements.csv") if r["d2"] in DISTANCES]
    if len(rows) != 238 or len({r["T"] for r in rows}) != 119:
        raise ValueError("Expected 119 data sets with two distances each.")
    return sorted(rows, key=lambda r: r["row"])


def predictions(rows):
    """Calculated values with the axes theory and measurement, and the largest error of the density."""
    T, log_z, values = traces()
    doping = {r["T"]: r["delta"] for r in rows}
    found, error = average(log_z, values, np.broadcast_to([SITES * (1 + doping[t]) for t in T], log_z.shape[:2]))
    place = {t: k for k, t in enumerate(T)}
    return np.array([found[:, place[r["T"]], int(r["d2"]) - 1] for r in rows]).T, np.abs(error).max() / SITES


def save_table(path, rows, digits):
    """Write a table with the given number of significant digits. Missing values are empty."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as f:
        out = csv.DictWriter(f, rows[0], lineterminator="\n")
        out.writeheader()
        out.writerows({k: ("" if np.isnan(v) else f"{v:.{digits}g}") if isinstance(v, float) else v for k, v in row.items()} for row in rows)


def main(output):
    rows = measured()
    value, error = (np.array([r[k] for r in rows]) for k in ("value", "err_ssFlip"))
    found, density = predictions(rows)
    print(f"{len(METHODS) * 119} density fits, largest error of the density {density:.2g} per site")
    save_table(output / "predictions.csv", [{"id": r["id"], "row": int(r["row"]), **dict(zip(METHODS, map(float, x)))} for r, x in zip(rows, found.T)], 13)

    exact, summary = found[METHODS.index("ed")], []
    for method, x in zip(METHODS, found):
        summary.append({"method": method, "points": len(rows), "mae_to_ed": np.nan if method == "ed" else float(np.abs(x - exact).mean()),
                        "mae": float(np.abs(x - value).mean()), "within": int((np.abs(x - value) <= error).sum())})
        print("{method}: mean absolute deviation {mae:.5f} from the experiment and {shift:.5f} from the exact result, {within} of {points} values within the error bars".format(
            **summary[-1], shift=np.abs(x - exact).mean()))
    save_table(output / "summary.csv", summary, 13)

    table = []
    for k, r in enumerate(rows):
        for theory in THEORIES:
            prediction = float(f"{found[METHODS.index(theory), k]:.13g}")
            inside = r["value"] - r["err_ssFlip"] <= prediction <= r["value"] + r["err_ssFlip"]
            table.append({"task": "chalopin-bonds", "id": r["id"], "row": int(r["row"]), "observable": DISTANCES[r["d2"]], "T": r["T"], "delta": r["delta"],
                          "value": r["value"], "err_lo": r["err_ssFlip"], "err_hi": r["err_ssFlip"], "theory": theory, "prediction": prediction,
                          "mc_se": "", "reason": "", "residual": prediction - r["value"], "finding": "within" if inside else "outside"})
    save_table(output / "comparison.csv", table, 14)


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else GENERATED)
