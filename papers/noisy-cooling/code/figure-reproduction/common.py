"""Shared loading and style. Reads data/, writes to code/figure-reproduction/generated/."""
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/src"))
ORANGE, BLUE, GREEN = (0.85, 0.33, 0.10), (0.22, 0.49, 0.72), (0.47, 0.67, 0.19)
PROTOCOLS = {"random": (ORANGE, "s", "random"), "sweep": (BLUE, "o", "sweep"), "single": (GREEN, "^", "single cycle")}
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True,
    "font.size": 9, "axes.labelsize": 11, "legend.fontsize": 8, "legend.frameon": False, "axes.linewidth": 1.1,
    "xtick.top": True, "ytick.right": True, "xtick.direction": "in", "ytick.direction": "in",
    "xtick.minor.visible": True, "ytick.minor.visible": True, "pdf.fonttype": 42})


def table(name):
    """Columns of data/<name>.csv; empty cells become nan."""
    with open(ROOT / "data" / f"{name}.csv") as f:
        rows = list(csv.DictReader(f))
    number = lambda x: float(x) if x else np.nan
    return {k: np.array([r[k] for r in rows] if k == "protocol" else [number(r[k]) for r in rows]) for k in rows[0]}


def select(t, **where):
    keep = np.all([t[k] == v for k, v in where.items()], axis=0)
    return {k: v[keep] for k, v in t.items()}


def panels():
    fig, axes = plt.subplots(1, 3, figsize=(7.0, 1.9), gridspec_kw=dict(wspace=0.42, left=0.085, right=0.99, bottom=0.23, top=0.95))
    for ax, s in zip(axes, "abc"):
        ax.text(-0.2, 1.0, f"({s})", transform=ax.transAxes, va="top", ha="right")
    return fig, axes


def symbols(ax, x, y, color, marker, label=None):
    ax.plot(x, y, marker, mfc=color, mec="k", mew=0.5, ms=4.5, label=label)


def dashed(ax, x, y):
    ax.plot(x, y, "--", color="k", lw=1.1)


def save(fig, name):
    out = Path(__file__).resolve().parent / "generated"
    out.mkdir(exist_ok=True)
    fig.savefig(out / name, metadata={"CreationDate": None})
