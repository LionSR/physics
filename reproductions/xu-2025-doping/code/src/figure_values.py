"""Write data/diagrammatic.csv and data/structure_factor.csv from four vector graphics in the source files of arXiv:2508.18041v2.

B. Currie, J. Sturt and E. Kozik give no table of their results. Their graphics contain the ends of all error bars as coordinates, and these
reproduce the three decimals of the values. Two of the graphics also contain the six cold clouds of the experiment, whose values were released.
They test the reading. data/README.md says where the files are. Needs pdftocairo from Poppler.
"""
import csv
import re
import subprocess
from argparse import ArgumentParser, RawDescriptionHelpFormatter
from hashlib import sha256
from pathlib import Path

import numpy as np

CHECKSUMS = {"near": "d11d2aa3973e4daba15b54a9dd4f8a606878d008f2fdb0c4839113e460abee1b",
             "diagonal": "10ad4b48940791fab61b7dd12e2f6106a5918efa56ecb4c309eb94af170ec9f3",
             "temperature": "37b3aae35cad0fd943b43ae164320cebc852a33beeed95acfe082c8d66cc1402",
             "sum": "9fdbb58d025848b15e8b8933bf4521d4d5c95c56433a3941ef3cbd79266cd739"}
LOWEST = {"near": (1, -0.35), "diagonal": (2, 0.0)}   # squared distance, and correlation at the lowest mark of the vertical axis. The marks are 0.05 apart.
STEP = 0.05   # also between the dopings and the temperatures, which start at zero
BLACK, BLUE, RED = (0, 0, 0), (10, 10, 44), (55, 0, 0)   # red, green and blue in percent
COLORS = {0.1: BLUE, 0.25: RED, "clouds": (23, 28, 43)}
TEMPERATURES = 0.1, 0.15, 0.25
MEASURED = Path(__file__).resolve().parents[2] / "data" / "measured.csv"


def segments(path):
    """Color and the two ends of every straight line of the graphic."""
    svg = subprocess.run(["pdftocairo", "-svg", path, "-"], capture_output=True, check=True, text=True).stdout
    for tag in re.findall(r"<path [^>]*>", svg):
        ends = re.fullmatch(r"M (\S+) (\S+) L (\S+) (\S+) ?", re.search(r' d="([^"]*)"', tag)[1])
        color = re.search(r'stroke="rgb\((\S+)%, (\S+)%, (\S+)%\)"', tag)
        if ends and color:
            yield tuple(round(float(c)) for c in color.groups()), np.array(ends.groups(), float).reshape(2, 2)


def marks(lines):
    """Positions of the marks of the horizontal and of the vertical axis."""
    short = [line for color, line in lines if color == BLACK and np.isclose(np.abs(line[1] - line[0]).max(), 3.5, atol=0.01)]
    return (np.unique([line[0][k] for line in short if line[0][k] == line[1][k]]) for k in (0, 1))


def points(path, lowest):
    """Temperature or "clouds", doping, its error, correlation and its error for every point with two error bars."""
    lines = list(segments(path))
    x, y = marks(lines)
    for name, wanted in COLORS.items():
        bars = [line for color, line in lines if color == wanted]
        for flat in (b for b in bars if b[0][1] == b[1][1]):
            for upright in (b for b in bars if b[0][0] == b[1][0]):
                (width, _), (_, height) = np.abs(flat[1] - flat[0]), np.abs(upright[1] - upright[0])
                if np.allclose(flat.mean(0), upright.mean(0), atol=0.02) and abs(width - height) > 0.02:   # equal bars belong to the legend
                    scale = np.array([STEP * (len(m) - 1) / (m[-1] - m[0]) for m in (x, y)])
                    center = (flat.mean(0) - (x[0], y[0])) * scale + (0, lowest)
                    yield name, center[0], width * scale[0] / 2, center[1], height * scale[1] / 2


def against_temperature(path, panel, lowest, step, wanted=BLACK):
    """Values and errors of one color at the three temperatures, from the panel between two heights on the page."""
    lines = [(color, line) for color, line in segments(path) if panel[0] < line[:, 1].min() and line[:, 1].max() < panel[1]]
    x, y = marks(lines)
    scale = step / (y[1] - y[0])
    found = {}
    for color, ((left, low), (right, high)) in lines:
        temperature = round(STEP * (left - x[0]) / (x[1] - x[0]), 3)
        if color == wanted and left == right and temperature in TEMPERATURES and abs(high - low) > 3.6:   # shorter lines are marks
            found[temperature] = lowest + scale * ((low + high) / 2 - y[0]), scale * abs(high - low) / 2
    return [found[t] for t in TEMPERATURES]


def write(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as f:
        out = csv.DictWriter(f, rows[0], lineterminator="\n")
        out.writeheader()
        out.writerows({k: v if k in ("T", "d2", "qx") else f"{v:.4f}" for k, v in row.items()} for row in rows)
    print("wrote", path, len(rows), "rows")


def main():
    parser = ArgumentParser(description=__doc__, formatter_class=RawDescriptionHelpFormatter)
    for name, text in (("near", "d_1,0v4.pdf"), ("diagonal", "d_1,1v3.pdf"), ("temperature", "both.pdf"), ("sum", "S_q_temperature_dependence_v5.pdf"),
                       ("folder", "folder for the two tables")):
        parser.add_argument(name, type=Path, help=text)
    options = parser.parse_args()
    for name, checksum in CHECKSUMS.items():
        if sha256(getattr(options, name).read_bytes()).hexdigest() != checksum:
            raise SystemExit(f"{getattr(options, name).name} is not the version that was used here")

    rows, largest = [], 0
    with open(MEASURED, newline="", encoding="utf-8") as f:
        released = [r for r in csv.DictReader(f) if r["region"] == "3"]
    for name, (d2, lowest) in LOWEST.items():
        found = list(points(getattr(options, name), lowest))
        clouds = np.array(sorted(p[1:] for p in found if p[0] == "clouds"))
        known = np.array(sorted([float(r[k]) for k in ("doping", "doping_err", "value", "error")] for r in released if r["d2"] == str(d2)))
        largest = max(largest, np.abs(clouds - known).max())
        rows += [dict(T=p[0], doping=p[1], doping_err=p[2], d2=d2, value=p[3], error=p[4]) for p in sorted(p for p in found if p[0] != "clouds")]
    print(f"largest difference to the released values of the six clouds: {largest:.5f}")

    # The diagonal correlation against the temperature. The point at the lowest temperature is also in the other graphic.
    diagonal = against_temperature(options.temperature, (37, 175), 0.06, 0.02)
    first = next(k for k, r in enumerate(rows) if (r["T"], r["d2"]) == (0.1, 2))
    print("difference of the point that appears in two graphics:", *np.abs(np.subtract(diagonal[0], [rows[first][k] for k in ("value", "error")])).round(5))
    value, error = diagonal[1]
    rows.insert(first + 3, dict(T=0.15, doping=0.1, doping_err=0.014, d2=2, value=value, error=error))   # doping as printed in the graphic
    write(options.folder / "diagrammatic.csv", rows)
    write(options.folder / "structure_factor.csv", [dict(T=t, qx=qx, value=value, error=error) for qx, color in (("pi", RED), ("2.79", BLUE))
                                                     for t, (value, error) in zip(TEMPERATURES, against_temperature(options.sum, (192, 272), 2, 1, color), strict=True)])


if __name__ == "__main__":
    main()
