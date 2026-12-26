"""Compute the tables of the model for several limits of the spin of a link.

usage: run.py [--output data]     (about 20 seconds)
"""
import argparse
import csv
from pathlib import Path

import numpy as np
from model import Model
from z2 import compare

GRID = 0.2 * 50 ** (np.arange(10) / 9)  # couplings of the experiment, ten points from 0.2 to 10
SPINS = (1, 2, 3, 4, 8, 12)  # twice the largest spin of a link


def write(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        out = csv.DictWriter(f, rows[0], lineterminator="\n")
        out.writeheader()
        out.writerows({k: f"{v:.8g}" if isinstance(v, float) else v for k, v in r.items()} for r in rows)


def transitions(models):
    """Level crossing and mass with density 1/2, with the plaquette on both sides of the crossing."""
    rows = []
    couplings = sorted({*np.round(np.arange(0.5, 2.501, 0.02), 2), *(float(g) for g in GRID if g > 0.4)})
    for largest, model in models.items():
        for g in map(float, couplings):
            m = model.crossing(g)
            row = {"twice_largest_spin": largest, "g": g, "breaking_mass": model.breaking(g), "crossing_mass": "" if m is None else m}
            for side in ("odd", "even"):
                state = model.lowest(g, m, side) if m is not None else {}
                row |= {f"density_{side}": state.get("density", ""), f"plaquette_{side}": state.get("plaquette", "")}
            rows.append(row)
    return rows


def sweeps(models):
    """Ground state against the mass at the two couplings that the report shows."""
    rows = []
    for largest, model in models.items():
        for name, g in (("0.737", GRID[3]), ("1.14", GRID[4])):
            for m in map(float, np.geomspace(0.01, 100, 241)):
                rows.append({"twice_largest_spin": largest, "coupling": name, "g": float(g), "m": m} | model.ground(float(g), m))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("data"))
    output = parser.parse_args().output
    output.mkdir(parents=True, exist_ok=True)
    models = {n: Model(n) for n in SPINS}
    write(output / "transitions.csv", transitions(models))
    write(output / "sweeps.csv", sweeps(models))
    write(output / "z2.csv", compare({n: models[n] for n in (1, 12)}, [1.1, float(GRID[4]), 1.2, 1.3]))


if __name__ == "__main__":
    main()
