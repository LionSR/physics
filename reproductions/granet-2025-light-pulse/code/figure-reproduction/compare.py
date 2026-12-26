"""Compare the averages of the device with the calculated circuits, point by point.

usage: compare.py

Reads data/measured.csv and data/circuits.csv and writes to generated/

- pairing.csv, distance.csv, direction.csv: one row per measurement and calculation,
- noise.csv: an estimate of the noise of the device with one parameter, set by the doublon density.

The prediction is the mean of the two clusters, and their difference is its numerical error. Only the exact circuit (`light`) is
judged, because the device did not run the circuit without light (`dark`) and the pulse in 12 steps (`small`).
"""
import csv

from common import GENERATED, read

PULSE = 0.75
TIMES = {"before": 0.0, "pulse": PULSE, "relax1": 1.5 * PULSE, "relax2": 2 * PULSE}
THEORIES = {"light": "light-2", "dark": "dark-2", "small": "light-12"}
FINER = {"light-12": "light-24", "horizontal-12": "horizontal-24"}
FIELD = {"bond_x": "along the field", "bond_y": "across the field"}
TASKS = {
    "pairing": {
        "staggered": "Staggered pair correlation, raw",
        "staggered_mitigated": "Staggered pair correlation, mitigated",
        "doublons": "Doublon density, raw",
        "doublons_mitigated": "Doublon density, mitigated",
    },
    "distance": {"distance1": "Nearest-neighbour part, raw", "distance2": "Distance-two part, raw"},
    "direction": dict.fromkeys(FIELD, "Nearest-neighbour pair correlation, raw"),
}


def tables():
    """Measured values with errors by stage and observable, and calculated ones by circuit, time and observable, one per cluster."""
    measured = {(r["stage"], r["observable"]): (r["value"], r["error"]) for r in read("measured.csv")}
    circuits = {}
    for r in read("circuits.csv"):
        circuits.setdefault((r["circuit"], round(r["time"], 9), r["observable"]), {})[r["cluster"]] = r["value"]
    return measured, circuits


def predict(circuits, name, time, observable):
    """Mean of the clusters and its numerical error, for small steps also from halving the step."""
    key = time, observable.removesuffix("_mitigated")
    values = circuits[name, *key].values()
    mean, error = sum(values) / len(values), max(values) - min(values)
    if name in FINER:
        finer = circuits[FINER[name], *key].values()
        error = max(error, abs(sum(finer) / len(finer) - mean))
    return mean, error


def comparison(task, measured, circuits):
    """One row per measurement and calculation."""
    for name, label in TASKS[task].items():
        for stage in ("horizontal",) if task == "direction" else TIMES:
            value, error = measured[stage, name]
            where = FIELD[name] if task == "direction" else TIMES[stage]
            for theory, circuit in THEORIES.items():
                if task == "direction":
                    circuit = circuit.replace("light", "horizontal")
                prediction, numerical = predict(circuits, circuit, TIMES.get(stage, PULSE), name)
                reason = "not_run" if theory != "light" else "cluster_size" if numerical > error else ""
                finding = "inconclusive" if reason else "within" if value - error <= prediction <= value + error else "outside"
                yield (f"light-pulse-{task}", theory, f"{name}-{stage}", label, where, value, error, error,
                       prediction, numerical, finding, reason)


def noise(measured, circuits):
    """Move the exact densities by a common fraction towards 1/4, their value in a completely random state.

    The measured doublon density sets the fraction. The staggered correlation is then a test.
    """
    for stage, time in TIMES.items():
        exact = {name: predict(circuits, "light-2", time, name)[0] for name in ("doublons", "staggered")}
        value, error = measured[stage, "doublons"]
        gap = 0.25 - exact["doublons"]
        fraction, width = (value - exact["doublons"]) / gap, error / abs(gap)
        yield stage, fraction, width, (1 - fraction) * exact["staggered"], width * abs(exact["staggered"]), *measured[stage, "staggered"]


def write(name, rows, columns):
    """Write a table with all digits, like those in data/."""
    GENERATED.mkdir(exist_ok=True)
    with open(GENERATED / name, "w", newline="", encoding="utf-8") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(columns.split())
        out.writerows(rows)
    print("wrote", name)


def main():
    measured, circuits = tables()
    for task in TASKS:
        where = "direction" if task == "direction" else "time"
        columns = f"task theory id observable {where} value err_lo err_hi prediction mc_se finding reason"
        write(f"{task}.csv", comparison(task, measured, circuits), columns)
    write("noise.csv", noise(measured, circuits),
          "stage fraction fraction_error staggered_estimate estimate_error staggered_measured measured_error")


if __name__ == "__main__":
    main()
