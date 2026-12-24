"""List the runs behind the paper, or score them and write the tables in data/.

usage: python code/src/tables.py commands <runs>
       python code/src/tables.py write <runs> <Archive.zip>

`runs` is a folder for the outputs of the solvers. The first form prints the commands of all runs that
are not there yet; they are independent and can go to a scheduler. The second form also needs the
published measurements (see processor.py). Only scores and averages of them are written.
"""

import csv
import os
import sys
from pathlib import Path

import numpy as np
from circuit import free, rmse, windows
from moments import project

DATA = Path(__file__).resolve().parents[2] / "data"
PHASES = [0.0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.6, 0.8, 1.0, 1.2, 1.5708, 2.4, 3.1416]
EXPERIMENT = 0.4
RANKS = {EXPERIMENT: [48, 64, 72, 96, 128, 192, 256, 384]}  # other phases: 72, 96, 128, 192, 384
WIDTHS = {EXPERIMENT: [11, 12, 13, 14, 15]}  # other phases: 13, 14
TRANSVERSE = {p: [224, 320, 448] for p in (0.0, 0.1, 0.2, 0.6, 0.8, 1.5708, 3.1416)} | {EXPERIMENT: [96, 160, 224, 320, 448]}  # other phases: 224, 320
GRID = [round(k * np.pi / 32, 4) for k in range(33)]  # rank 384, for the double occupancy
PROGRAM = {"moments": "moments.py {sites} {phase} {size}", "transverse": "transverse.py {sites} {phase} {size}", "exact": "circuit.py exact {sites} {phase}"}


def runs():
    """All calculations as (method, sites, phase, size)."""
    for phase in PHASES:
        for rank in RANKS.get(phase, [72, 96, 128, 192, 384]):
            yield "moments", 60, phase, rank
        for rank in (96, 192, 384):
            yield "moments", 16, phase, rank
        for rank in TRANSVERSE.get(phase, [224, 320]):
            yield "transverse", 60, phase, rank
        widths = {w - k for w in WIDTHS.get(phase, [13, 14]) for k in (0, 1)}
        for sites in sorted(widths | {16}):
            yield "exact", sites, phase, 0
    for phase in GRID:
        yield "moments", 60, phase, 384


def name(folder, method, sites, phase, size):
    end = ".npy" if method == "exact" else f"_{size}.npz"
    return Path(folder) / f"{method}_{sites}_{phase:.4f}{end}"


def load(folder, method, sites, phase, size=0):
    data = np.load(name(folder, method, sites, phase, size))
    return data if method == "exact" else data["projected"]


def write(name, header, rows):
    with open(DATA / name, "w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(header)
        out.writerows(rows)
    print("wrote", name, len(rows))


def scores(folder, archive):
    """Root-mean-square errors over 30 steps, of 2L occupations and L(2L - 1) pairs."""
    from processor import read

    rows = []

    def score(sites, phase, method, size, table, reference, values):
        one, two = rmse(table, reference)
        rows.append((sites, phase, method, size, values, f"{one:.6f}", f"{two:.6f}"))

    for phase in PHASES:
        exact16 = load(folder, "exact", 16, phase)
        for rank in (96, 192, 384):
            score(16, phase, "moments", rank, load(folder, "moments", 16, phase, rank), exact16, "exact")
        known = phase in (0.0, 3.1416)
        best = max(TRANSVERSE.get(phase, [224, 320]))
        reference = free(60) if known else load(folder, "transverse", 60, phase, best)
        values = "exact" if known else f"transverse {best}"
        for rank in RANKS.get(phase, [72, 96, 128, 192, 384]):
            score(60, phase, "moments", rank, load(folder, "moments", 60, phase, rank), reference, values)
        for width in WIDTHS.get(phase, [13, 14]):
            table = windows(60, width, lambda w: load(folder, "exact", w, phase))
            score(60, phase, "cores", width, table, reference, values)
        for rank in TRANSVERSE.get(phase, [224, 320]):
            if known or rank != best:
                score(60, phase, "transverse", rank, load(folder, "transverse", 60, phase, rank), reference, values)
        if phase == EXPERIMENT:
            score(60, phase, "moments, not projected", 96, np.load(name(folder, "moments", 60, phase, 96))["raw"], reference, values)
            for series in ("raw", "readout mitigation", "readout mitigation and decay recovery"):
                measured = read(archive, series)
                score(60, phase, f"processor, {series}", 0, measured, reference, values)
            score(60, phase, f"processor, {series}, projected", 0, project(measured), reference, values)
    write("errors.csv", ("sites", "phase", "method", "size", "reference", "occupations", "pairs"), rows)


def reach(table):
    """Root-mean-square distance in sites of all pairs of modes, weighted with the squared covariance."""
    n = table.diagonal()
    squares = (table - np.outer(n, n)) ** 2
    np.fill_diagonal(squares, 0)
    site = np.arange(len(n)) // 2
    return np.sqrt((squares * (site[:, None] - site) ** 2).sum() / squares.sum())


def correlations(folder, archive):
    """Doubly occupied sites per site and range of the covariances after 1, 2, 5, 10, 20 and 30 steps."""
    from processor import read

    i = np.arange(0, 120, 2)
    steps = (1, 2, 5, 10, 20, 30)
    rows = []
    sources = [("moments 384", p, load(folder, "moments", 60, p, 384)) for p in GRID]
    sources += [("transverse", p, load(folder, "transverse", 60, p, max(TRANSVERSE.get(p, [320])))) for p in PHASES]
    sources += [("exact", p, free(60)) for p in (0.0, 3.1416)]
    sources += [("processor", EXPERIMENT, read(archive, "readout mitigation and decay recovery"))]
    for source, phase, table in sources:
        rows += [(source, phase, t, f"{table[t][i, i + 1].mean():.5f}", "" if source == "processor" else f"{reach(table[t]):.3f}") for t in steps]
    write("correlations.csv", ("source", "phase", "step", "double_occupancy", "range"), rows)


def distances(folder, archive):
    """Root-mean-square errors of the pairs at every distance in sites, at the phase of the experiment."""
    from processor import read

    reference = load(folder, "transverse", 60, EXPERIMENT, max(TRANSVERSE[EXPERIMENT]))
    tables = {
        "moments 96": load(folder, "moments", 60, EXPERIMENT, 96),
        "cores 14": windows(60, 14, lambda w: load(folder, "exact", w, EXPERIMENT)),
        "processor": read(archive, "readout mitigation and decay recovery"),
    }
    p, q = np.triu_indices(120, 1)
    distance = q // 2 - p // 2
    squares = {k: ((x - reference)[1:, p, q] ** 2).mean(0) for k, x in tables.items()}
    rows = [(d, (distance == d).sum(), *(f"{np.sqrt(s[distance == d].mean()):.6f}" for s in squares.values())) for d in range(60)]
    write("distances.csv", ("distance", "pairs", *tables), rows)


def tables(folder):
    """The occupations and pair occupations of the experiment, one row per pair of modes."""
    x = load(folder, "transverse", 60, EXPERIMENT, max(TRANSVERSE[EXPERIMENT]))
    label = [f"{site}{spin}" for site in range(60) for spin in ("u", "d")]
    rows = [(label[p], label[q], *(f"{v:.4f}" for v in x[1:, p, q])) for p in range(120) for q in range(p, 120)]
    write("occupations.csv", ("p", "q", *(f"step{t}" for t in range(1, 31))), rows)


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "commands":
        for method, sites, phase, size in dict.fromkeys(runs()):
            out = name(sys.argv[2], method, sites, phase, size)
            if not os.path.exists(out):
                print("python code/src/" + PROGRAM[method].format(sites=sites, phase=phase, size=size), out)
    elif len(sys.argv) == 4 and sys.argv[1] == "write":
        scores(*sys.argv[2:])
        correlations(*sys.argv[2:])
        distances(*sys.argv[2:])
        tables(sys.argv[2])
    else:
        sys.exit(__doc__)
