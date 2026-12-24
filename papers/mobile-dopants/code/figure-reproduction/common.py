"""Shared loading and style. Reads data/, writes to code/figure-reproduction/generated/."""
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
DATA, OUTPUT = HERE.parents[1] / "data", HERE / "generated"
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


def value(rows, column="value", **where):
    """The entry of the only row with the given values."""
    found = [r for r in rows if all(r[k] == v for k, v in where.items())]
    assert len(found) == 1, (where, len(found))
    return found[0][column]


def save(fig, name):
    OUTPUT.mkdir(exist_ok=True)
    fig.savefig(OUTPUT / f"{name}.pdf", metadata={"CreationDate": None})
    fig.savefig(OUTPUT / f"{name}.png", dpi=220)
    plt.close(fig)
    print("wrote", OUTPUT.relative_to(HERE.parents[1]) / f"{name}.pdf")
