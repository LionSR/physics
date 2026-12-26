"""Tables, figures and claim checks for the scripts in this folder. They read data/ and write to generated/."""
import csv
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
DATA, GENERATED = ROOT / "data", Path(__file__).resolve().parent / "generated"
INK, BLUE, RUST, GRAY = "#202C35", "#176597", "#B54D22", "#68747C"
FULL = 12.0
"""Twice the largest spin of a link in the calculation that stands for the full theory."""
STYLES = {1.0: dict(color=GRAY, lw=1.2, ls=(0, (4, 2))), 2.0: dict(color="#8DB9D6", lw=1.4), 3.0: dict(color=BLUE, lw=1.4), FULL: dict(color=RUST, lw=1.8)}
NAMES = {1.0: "$j\\leq1/2$", 2.0: "$j\\leq1$", 3.0: "$j\\leq3/2$", FULL: "full SU(2)"}
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7.5, "mathtext.fontset": "dejavusans", "axes.titlesize": 7.5, "axes.titlelocation": "left",
    "axes.labelsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7.5, "legend.frameon": False,
    "legend.handlelength": 2.2, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.55, "axes.edgecolor": GRAY,
    "xtick.color": GRAY, "ytick.color": GRAY, "xtick.labelcolor": INK, "ytick.labelcolor": INK, "xtick.major.width": 0.55, "ytick.major.width": 0.55,
    "xtick.major.size": 3, "ytick.major.size": 3, "text.color": INK, "axes.labelcolor": INK, "lines.markersize": 3, "lines.markeredgewidth": 0.9,
})


def read(name):
    """Rows of a table. Numbers become floats, and an empty cell nan."""
    def convert(text):
        try:
            return float(text or "nan")
        except ValueError:
            return text

    with open(DATA / name, newline="", encoding="utf-8") as f:
        return [{k: convert(v) for k, v in row.items()} for row in csv.DictReader(f)]


def save(fig, name):
    GENERATED.mkdir(exist_ok=True)
    fig.savefig(GENERATED / f"{name}.png", dpi=200, facecolor="white", metadata={"Software": None})
    plt.close(fig)
    print("wrote", (GENERATED / f"{name}.png").relative_to(ROOT))


class Claims:
    """Compare sentences of report.md, README.md and AGENTS.md with values calculated from the tables."""

    def __init__(self):
        files = ("paper/report.md", "README.md", "AGENTS.md")
        self.text = " ".join(" ".join((ROOT / f).read_text(encoding="utf-8").split()) for f in files)
        self.results = []

    def report(self, good, text, found):
        self.results.append(bool(good))
        print("ok  " if good else "FAIL", f"{text}  [{found}]")

    def number(self, text, *values):
        """The text occurs, and every number in braces is the calculated value, rounded."""
        printed = re.findall(r"\{(.*?)\}", text)
        plain = re.sub(r"[{}]", "", text)
        good = plain in self.text and all(f"{v:.{len(p.partition('.')[2])}f}" == p for p, v in zip(printed, values, strict=True))
        self.report(good, plain, ", ".join(f"{v:.4g}" for v in values))

    def words(self, text, low, value, high):
        """The sentence occurs, and the value behind it lies between two limits."""
        self.report(text in self.text and low <= value <= high, text, f"{low:g} <= {value:.4g} <= {high:g}")

    def row(self, line):
        """The calculated row of a table occurs."""
        self.report(" ".join(line.split()) in self.text, line, "row of a table")

    def finish(self):
        """Print the verdict and return the exit status."""
        print("all claims agree with the tables" if all(self.results) else f"{self.results.count(False)} claim(s) FAILED")
        return not all(self.results)
