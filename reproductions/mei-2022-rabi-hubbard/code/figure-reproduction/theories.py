"""Name, colour and line of every theory, the same in all figures, and curves from the tables."""
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from common import BLUE, GOLD, GRAY, INK, RUST, TEAL, read

NAMES = {
    "exact": "exact", "ramp": "exact evolution along the ramp", "dmrg": "DMRG, at most 24 phonons per ion", "published": "published DMRG",
    "variational": "variational state, no limit on phonons", "harmonic": "harmonic approximation",
}
LINES = {
    "exact": {"color": BLUE, "lw": 1.3}, "ramp": {"color": BLUE, "lw": 1.1, "ls": (0, (7, 1.5))}, "dmrg": {"color": TEAL, "lw": 1.3}, "published": {"color": GRAY, "lw": 1.1, "ls": (0, (4, 1.6))},
    "variational": {"color": RUST, "lw": 1.1, "ls": (0, (1, 1.2))}, "harmonic": {"color": GOLD, "lw": 1.1, "ls": (0, (5, 1.5, 1, 1.5))},
}
MEASURED = {"color": INK, "ls": "none", "marker": "o", "ms": 3.2, "elinewidth": 0.7, "zorder": 5}


def handles(*theories, band=None, **names):
    """Legend entries for the experiment, the given theories and the band of the color `band`. `names` replaces some of the names."""
    lines = [Line2D([], [], label={**NAMES, **names}[t], **LINES[t]) for t in theories]
    drift = [Patch(color=band, alpha=0.18, lw=0, label=names.get("drift", "trap frequency shifted by up to 0.3 kHz"))] if band else []
    return [Line2D([], [], color=INK, ls="none", marker="o", ms=3.2, label="experiment (Mei et al.)"), *lines, *drift]


def band(ax, *curves, color):
    """The range between the lowest and the highest of several curves with the same horizontal values."""
    values = np.array([c[1] for c in curves])
    ax.fill_between(curves[0][0], values.min(0), values.max(0), color=color, alpha=0.18, lw=0)


def table(name, *columns, **chosen):
    """Columns of the rows with the chosen values, sorted by the first column."""
    rows = sorted((tuple(r[c] for c in columns) for r in read(name) if all(r[k] == v for k, v in chosen.items())), key=lambda r: r[0])
    return np.array(rows).T
