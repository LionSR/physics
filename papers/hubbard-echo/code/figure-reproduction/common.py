"""Shared loading and style. Reads data/, writes to code/figure-reproduction/generated/."""
import csv, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
plt.rcParams.update({"font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 8, "legend.fontsize": 6, "legend.frameon": False,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .6, "xtick.major.width": .6,
                     "ytick.major.width": .6, "lines.linewidth": 1.1, "mathtext.fontset": "cm", "font.family": "serif",
                     "font.serif": ["CMU Serif", "cmr10", "DejaVu Serif"], "axes.formatter.use_mathtext": True, "pdf.fonttype": 42})
BLUES = ["#9ecae1", "#6baed6", "#3182bd", "#08519c"]
BLUE, ORANGE, GRAY, RED = "#2166ac", "#e08214", "#7f7f7f", "#c0392b"


def table(name):
    with open(os.path.join(ROOT, "data", name)) as f:
        return [{k: float(v) if v else np.nan for k, v in r.items()} for r in csv.DictReader(f)]


def column(rows, key, **where):
    return np.array([r[key] for r in rows if all(r[k] == v for k, v in where.items())])


def save(fig, name):
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "generated")
    os.makedirs(out, exist_ok=True)
    fig.savefig(os.path.join(out, name), metadata={"CreationDate": None})
    plt.close(fig)
