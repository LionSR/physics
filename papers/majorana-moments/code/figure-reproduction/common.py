"""Shared loading and style. Reads data/, writes to code/figure-reproduction/generated/."""
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
DATA, OUTPUT = HERE.parents[1] / "data", HERE / "generated"
PROCESSOR = "processor, readout mitigation and decay recovery"  # full error mitigation, as in the paper
BLUE, ORANGE, INK, GRAY, GRID = "#257de0", "#f47230", "#1f1f1f", "#6b6b6b", "#d5d5d5"
plt.rcParams.update({
    "font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 8, "legend.fontsize": 6.5, "legend.frameon": False, "axes.spines.top": False,
    "axes.spines.right": False, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "lines.linewidth": 1.3, "mathtext.fontset": "cm", "font.family": "serif", "font.serif": ["CMU Serif", "cmr10", "DejaVu Serif"],
    "axes.formatter.use_mathtext": True, "pdf.fonttype": 42,
})


def read(name, **where):
    """Rows of a table in data/ with numbers converted, restricted to the given values."""
    def convert(text):
        try:
            return float(text)
        except ValueError:
            return text

    with open(DATA / name, newline="") as f:
        rows = [{k: convert(v) for k, v in row.items()} for row in csv.DictReader(f)]
    return [r for r in rows if all(r[k] == v for k, v in where.items())]


def value(rows, column, **where):
    """The entry of the only row with the given values."""
    found = [r for r in rows if all(r[k] == v for k, v in where.items())]
    assert len(found) == 1, (where, len(found))
    return found[0][column]


def error(method, size=0, phase=0.4, sites=60):
    """Errors of occupations and pairs in units of 0.001."""
    rows = read("errors.csv", method=method, size=size, phase=phase, sites=sites)
    return np.array([1e3 * value(rows, k) for k in ("occupations", "pairs")])


def seconds(method, size):
    """Median time of the repetitions on one core."""
    return np.median([r["seconds"] for r in read("timing.csv", method=method, size=size)])


def save(fig, name):
    OUTPUT.mkdir(exist_ok=True)
    fig.savefig(OUTPUT / f"{name}.pdf", metadata={"CreationDate": None})
    fig.savefig(OUTPUT / f"{name}.png", dpi=220)
    plt.close(fig)
    print("wrote", OUTPUT.relative_to(HERE.parents[1]) / f"{name}.pdf")
