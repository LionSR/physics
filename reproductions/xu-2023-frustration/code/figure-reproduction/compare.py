"""Compare the two mixtures of Gaussian states with the measured spin correlations.

usage: compare.py

The script puts the calculated value next to every measured one, judges it and writes `generated/comparison.csv`. It also tests
that the structure factors in `data/cuts.csv` are the Fourier transforms of the calculated correlations in `data/estimates.csv`.
"""
import csv
import sys
from functools import cache

import numpy as np

from common import DATA, GENERATED, read

THEORIES = ("longitudinal", "rotated")
"""Names in the tables of the mixture of Gaussian states with a fixed spin axis, and of the same mixture averaged over all axes."""
PARAMETERS = {0.0265: (9.7, 0.26), 0.26: (8.9, 0.33), 0.57: (8.2, 0.34), 0.75: (8.2, 0.32), 0.97: (9.2, 0.39)}
"""Diagonal hopping t'/t of the five lattices, with U/t and T/t of the experiment at half filling."""
MAPS = (0.0265, 0.57, 0.75, 0.97)
"""Lattices with a measured map of the correlations (Fig. 2a of the paper)."""
CUTS = (0.0265, 0.97)
"""Lattices with a structure factor (Fig. 2d)."""
L = 8
DISPLACEMENTS = np.array([(x, y) for y in range(-L // 2, L // 2) for x in range(-L // 2, L // 2)])
"""All displacements on the periodic lattice of L x L sites."""
Z = np.arange(33) / 32
VERTICES = np.array([[0, 0], [-2, 1], [-1, 2], [0, 0]]) / 3
PATH = 2 * np.pi * np.stack([np.interp(Z, np.arange(4) / 3, v) for v in VERTICES.T], axis=1)
"""Momenta on the line from Gamma over K and K' to Gamma, at the fractions Z of its length. M lies in the middle."""


def orbit(x, y):
    """Representative of a displacement under inversion and exchange of the two axes, the symmetries of the lattice."""
    a, b = sorted((abs(x), abs(y)), reverse=True)
    return a, -b if x * y < 0 else b


def visible(x, y):
    """Displacements that Fig. 2a of the paper shows: at most three steps on the triangular lattice."""
    return max(abs(x), abs(y), abs(x - y)) <= 3


HEXAGON = [(x, y) for x in range(-3, 4) for y in range(-3, 4) if visible(x, y)]
"""The 37 displacements of Fig. 2a."""


def transform(sites, values, q, *, periodic):
    """Structure factor, the sum of the correlations times exp(i q d) over the displacements d in the last axis of `values`.

    On the periodic lattice a displacement by half the period has two images, which share its weight equally.
    """
    phase = 1.0
    for x, k in zip(np.transpose(sites), np.transpose(q)):
        wave = np.exp(1j * np.outer(x, k))
        phase = phase * np.where(periodic & (abs(x) == L // 2)[:, None], wave.real, wave)
    out = values @ phase
    if abs(out.imag).max() > 1e-9:
        raise ArithmeticError("The correlations should be symmetric under inversion.")
    return out.real


@cache
def calculated():
    """Rows of `estimates.csv` by theory, t'/t and displacement."""
    rows = read("estimates.csv")
    if any((r["U"], r["T"]) != PARAMETERS[r["tp"]] for r in rows):
        raise ValueError("The calculation should have the parameters of the experiment.")
    return {(r["theory"], r["tp"], int(r["dx"]), int(r["dy"])): r for r in rows}


def measured_map(tp):
    """Measured correlations and errors by displacement, for both directions of every bond."""
    half = {(int(r["dx"]), int(r["dy"])): (r["value"], r["error"]) for r in read("measurements.csv") if (r["panel"], r["tp"]) == ("a", tp)}
    return {**half, **{(-x, -y): v for (x, y), v in half.items()}}


def published_cut(tp):
    """Fig. 2d of the paper at the momenta PATH: measured values, their errors, and the lower and upper edge of the simulation."""
    columns = "value", "error", "simulation_low", "simulation_high"
    return np.transpose([[r[k] for k in columns] for r in read("published_cuts.csv") if r["tp"] == tp])


def structure_factors():
    """For both lattices with a structure factor: rows of `published_cut`, and mean and error of both versions of the mixture."""
    out = {}
    for tp in CUTS:
        curves = ([(r["prediction"], r["mc_se"]) for r in read("cuts.csv") if (r["theory"], r["tp"]) == (t, tp)] for t in THEORIES)
        out[tp] = published_cut(tp), {t: np.transpose(c) for t, c in zip(THEORIES, curves)}
    return out


def check_transforms():
    """Largest difference between the structure factors in the table and the transforms of the calculated correlations."""
    cells, curves, worst = calculated(), structure_factors(), 0.0
    for tp in CUTS:
        for theory in THEORIES:
            values = np.array([cells[theory, tp, *orbit(*d)]["prediction"] for d in DISPLACEMENTS])
            worst = max(worst, abs(transform(DISPLACEMENTS, values, PATH, periodic=True) - curves[tp][1][theory][0]).max())
    return worst


def judge(value, error, cell):
    """Reason for an open verdict, and the verdict. The chains must agree with each other and be more precise than the experiment."""
    prediction, sampling = float(cell["prediction"]), float(cell["mc_se"])
    if cell["spin_explored"] != "True" or float(cell["max_rhat"]) > 1.05:
        return "chain_check", "inconclusive"
    if sampling > error:
        return "sampling_error", "inconclusive"
    return "", "within" if value - error <= prediction <= value + error else "outside"


def comparison():
    """Rows for the measured values of Figs. 2a and 2b and both theories. Numbers of the tables are copied as text."""
    measured, estimates = ([*csv.DictReader((DATA / name).read_text(encoding="utf-8").splitlines())] for name in ("measurements.csv", "estimates.csv"))
    cells = {(c["theory"], c["tp"], int(c["dx"]), int(c["dy"])): c for c in estimates}
    rows = []
    for theory in THEORIES:
        for r in measured:
            x, y = int(r["dx"]), int(r["dy"])
            if not visible(x, y):
                continue
            cell = cells[theory, r["tp"], *orbit(x, y)]
            value, error = float(r["value"]), float(r["error"])
            reason, finding = judge(value, error, cell)
            rows.append({
                **{k: r[k] for k in ("panel", "tp", "dx", "dy", "row", "inverse_row", "column", "value")},
                "id": f"xu23-2{r['panel']}-{r['row']}-{r['column']}", "task": "xu-frustration-half",
                "observable": "a · Spin correlations" if r["panel"] == "a" else f"b · Bond ({x},{y})", "err_lo": r["error"], "err_hi": r["error"],
                "theory": theory, **{k: cell[k] for k in ("U", "T", "prediction", "mc_se", "chains", "max_rhat", "spin_explored")},
                "reason": reason, "residual": float(cell["prediction"]) - value, "finding": finding,
            })
    return rows


def main():
    rows = comparison()
    GENERATED.mkdir(exist_ok=True)
    with open(GENERATED / "comparison.csv", "w", newline="", encoding="utf-8") as f:
        out = csv.DictWriter(f, rows[0], lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
    same = (GENERATED / "comparison.csv").read_bytes() == (DATA / "comparison.csv").read_bytes()
    print(f"comparison.csv: {len(rows)} rows,", "identical with data/comparison.csv" if same else "DIFFERENT from data/comparison.csv")
    worst = check_transforms()
    print(f"cuts.csv: {sum(1 for _ in read('cuts.csv'))} structure factors differ from the transforms of the correlations by at most {worst:.1e}")
    return not (same and worst < 1e-12)


if __name__ == "__main__":
    sys.exit(main())
