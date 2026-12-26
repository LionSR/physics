"""Measured, published and calculated spin correlations of the doped Hubbard model, and data/comparison.csv from the other tables.

A correlation is multiplied by -1 if an odd number of steps leads from one site to the other, so an alternating pattern gives
positive values. The excess is the correlation minus that of the approximate simulation at the same doping and temperature.
"""
from functools import cache

import numpy as np

from common import GENERATED, read, write

DISTANCES = (1, 2, 4, 5)   # squared distances
NAMES = {1: "1", 2: "√2", 4: "2", 5: "√5"}
CLOUDS = ("DS3", "DS4", "DS5", "DS6", "DS7", "DS8")   # from low to high doping
RADII = (3, 4, 5)   # of the three regions, which contain each other
FIDELITY, FIDELITY_ERR = 0.994, 0.006   # share of the sites that the camera reads correctly
TEMPERATURES = {"CP-AFQMC": (0, 0.1, 0.15, 0.25, 0.33), "DQMC": (0.25, 0.33)}
RANGE = 0.0495, 0.21   # dopings of the averages at higher temperatures, up to those of the clouds. Below, the approximate simulation has only the point at half filling.
STARTS = "full stripes", "half-filled stripes", "random holes"   # patterns of holes from which the tensor networks were prepared
LARGE = dict(lattice="16x16", D=16)   # the most accurate states on the larger lattice, not optimized further
SMALL = dict(lattice="8x8", D=20, start="full stripes", preparation="optimized")   # the state with the lowest energy on the smaller lattice
WHOLE = "v4_D16", "opt16_D16", "opt20_D20"   # states with full stripes on the smaller lattice that were also averaged over all sites


def sign(d2):
    return (-1) ** round(d2)


@cache
def published(method, temperature, d2):
    """Doping, correlation, its error and the error of the doping, sorted by the doping."""
    rows = [r for r in read("published_simulations.csv") if (r["method"], r["T"], r["d2"]) == (method, temperature, d2)]
    return np.array(sorted((1 - r["density"], sign(d2) * r["value"], r["error"], np.nan_to_num(r["density_err"])) for r in rows)).T


def simulation(method, temperature, d2, doping, column=1):
    """A published simulation (column 1) or its error (column 2), interpolated linearly in the doping and in the temperature."""
    curves = [published(method, t, d2) for t in TEMPERATURES[method]]
    values = np.array([np.interp(doping, x[0], x[column]) for x in curves])
    return np.array([np.interp(temperature, TEMPERATURES[method], v) for v in values.T])


def slope(temperature, d2, doping, step=0.01):
    """Change of the approximate correlation with the doping."""
    low, high = np.maximum(doping - step, 0), doping + step
    return (simulation("CP-AFQMC", temperature, d2, high) - simulation("CP-AFQMC", temperature, d2, low)) / (high - low)


@cache
def equation_of_state():
    """Share of sites with one atom and doping in the approximate simulation of the ground state, sorted by the first."""
    rows = {(r["singlon"], 1 - r["density"]) for r in read("published_simulations.csv") if r["method"] == "CP-AFQMC" and r["T"] == 0}
    return np.array(sorted(rows)).T


def doping_of(singlon, fidelity=FIDELITY):
    """The conversion of the authors from the measured share of sites with one atom to the doping."""
    return np.interp(np.asarray(singlon) / fidelity, *equation_of_state())


@cache
def cloud_rows(region, d2):
    rows = {r["dataset"]: r for r in read("measured.csv") if (r["region"], r["d2"]) == (region, d2)}
    return [rows[name] for name in CLOUDS]


def measured(region, d2, fidelity=FIDELITY):
    """Doping, correlation, its error and the error of the doping for the six clouds. The last one contains only the error of the density."""
    rows = cloud_rows(region, d2)
    singlon, error = np.array([(r["singlon"], r["singlon_err"]) for r in rows]).T
    return np.array([doping_of(singlon, fidelity), [sign(d2) * r["value"] for r in rows], [r["error"] for r in rows],
                     (doping_of(singlon - error, fidelity) - doping_of(singlon + error, fidelity)) / 2])


def inside(points):
    """The points in the range of dopings of the averages at higher temperatures."""
    return points[:, (points[0] > RANGE[0]) & (points[0] < RANGE[1])]


def warm(temperature, d2):
    """The warmer measurement in the format of `measured`."""
    rows = [r for r in read("warm.csv") if (r["T"], r["d2"]) == (temperature, d2)]
    return inside(np.array([(1 - r["density"], sign(d2) * r["value"], r["error"], r["density_err"]) for r in rows]).T)


def expansion(temperature, d2):
    """The published series expansion for an infinite lattice, at the distances 1 and √2 (only √2 at T = 0.15t), in the format of `measured`."""
    rows = [r for r in read("diagrammatic.csv") if (r["T"], r["d2"]) == (temperature, d2)]
    return np.array([(r["doping"], sign(d2) * r["value"], r["error"], r["doping_err"]) for r in rows]).T


def excess(points, temperature, d2, method="CP-AFQMC"):
    """Correlation minus a published simulation at the same doping, and its error from the correlation, the doping and the simulation."""
    doping, value, error, doping_err = points
    noise = simulation(method, temperature, d2, doping, column=2)
    return value - simulation(method, temperature, d2, doping), np.sqrt(error**2 + (slope(temperature, d2, doping) * doping_err) ** 2 + noise**2)


def average(values, errors):
    """Mean, and the larger of its two errors: from the errors of the values or from their scatter. A single value keeps its error."""
    n = len(values)
    return np.mean(values), max(np.sqrt(np.sum(np.square(errors))) / n, np.std(values, ddof=1) / np.sqrt(n) if n > 1 else 0)


@cache
def networks():
    """The tensor-network states of data/peps.csv, one dictionary per state and region, with the correlations by squared distance."""
    states = {}
    for r in read("peps.csv"):
        state = states.setdefault((r["state"], r["region"]), dict(r, spin={}))
        if r["observable"] == "spin":
            state["spin"][round(r["d2"])] = sign(r["d2"]) * r["value"], r["err"]
        else:
            state[r["observable"]] = r["value"], r["err"]
    return list(states.values())


def network(region="interior", **entries):
    """The states with these entries, averaged over a region, for example network(lattice="16x16", D=16)."""
    return [s for s in networks() if s["region"] == region and all(s[key] == value for key, value in entries.items())]


def network_points(states, d2):
    """A list of states in the format of `measured`."""
    return np.array([(s["doping"], *s["spin"][d2], s["doping_err"]) for s in states]).T


def half_filled(state, d2):
    """Correlation of a state without holes minus the published exact one for 12 x 12 sites with an edge, and the error of the difference."""
    exact = next(r for r in read("half_filling.csv") if r["d2"] == d2)
    value, error = state["spin"][d2]
    return value - sign(d2) * exact["value"], np.hypot(error, exact["error"])


def comparison():
    """One row for every measured correlation of the smallest region and two temperatures of the approximate simulation."""
    for temperature in (0.0, 0.1):
        for d2 in DISTANCES:
            doping, value, error, _ = points = measured(3, d2)
            difference, total = excess(points, temperature, d2)
            for k, name in enumerate(CLOUDS):
                yield {"theory": "CP-AFQMC", "T": temperature, "dataset": name, "doping": doping[k], "d2": d2, "value": value[k], "error": error[k],
                       "total_error": total[k], "prediction": value[k] - difference[k], "residual": -difference[k],
                       "finding": "within" if abs(difference[k]) <= total[k] else "outside"}


if __name__ == "__main__":
    write(GENERATED / "comparison.csv", list(comparison()))
    print("wrote generated/comparison.csv")
