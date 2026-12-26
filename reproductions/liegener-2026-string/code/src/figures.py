"""Read the measured points and the exact curves from the vector graphics of Figs. 2 and 4 of arXiv:2612.15713v1.

usage: figures.py FOLDER [--output data]
FOLDER is `new_experimental_figures` of the source of the paper. Needs the program `pdftocairo` of poppler.
"""
import argparse
import hashlib
import re
import subprocess
from pathlib import Path

import numpy as np
from run import write

SOURCES = {
    "mesons_baryons_magnetic_paper.pdf": "b030daca7fb9456cd6c96f3e05c6b2c4b81baa58d35c3a35bfe901b0e0a8164d",
    "energy_stack_paper.pdf": "daf03c7a1244217c85141e95cd8c7f1ec6174edfc2fab63833ae420ff076081f",
}
STAGES = {"rgb(0%, 27": "raw", "rgb(100%, 66": "REM", "rgb(12.9": "REM+ODR+PS"}
# Panels of each file from left to right and from top to bottom: figure, coupling, quantity, values of the labelled ticks
PANELS = {
    "mesons_baryons_magnetic_paper.pdf": [
        ("4a", "1.14", "mesons", (0, 0.5, 1)),
        ("4b", "1.14", "baryons", (-0.1, 0, 0.1, 0.2)),
        ("4c", "1.14", "magnetic", (-2, -1, 0)),
    ],
    "energy_stack_paper.pdf": [None, ("2b", "1.14", "density", (0, 0.5, 1)), None, ("2d", "0.737", "density", (0, 0.5, 1))],
}


def strokes(pdf):
    """Lines of a page as (color, width, points)."""
    svg = subprocess.run(["pdftocairo", "-svg", str(pdf), "-"], capture_output=True, text=True, check=True).stdout
    for tag in re.findall(r"<path([^>]*)/>", svg.partition("</defs>")[2]):
        color, width = (re.search(rf' {k}="([^"]*)"', tag) for k in ("stroke", "stroke-width"))
        if color and width:
            path = re.search(r' d="([^"]*)"', tag)[1]
            yield color[1], float(width[1]), np.array(re.findall(r"[ML] (\S+) (\S+)", path), float)


def length(p, axis):
    return abs(p[1, axis] - p[0, axis])


def read(pdf, panels):
    """Measured points and vertices of the exact curve of every panel."""
    lines = list(strokes(pdf))
    black = [p for color, width, p in lines if color == "rgb(0%, 0%, 0%)" and width == 0.8 and len(p) == 2]
    left = {}
    for p in black:
        if length(p, 1) > 50:
            left.setdefault((round(p[:, 1].min(), 1), round(p[:, 1].max(), 1)), []).append(p[0, 0])
    frames = sorted((min(x[i : i + 2]), -top, bottom, max(x[i : i + 2])) for (bottom, top), x in left.items() for i in range(0, len(x), 2))
    measured, exact = [], []
    for (x0, minus_y1, y0, x1), panel in zip(frames, panels, strict=True):
        if panel is None:
            continue
        y1 = -minus_y1  # negative in the tuple, so that the upper panel comes first
        inside = lambda p: x0 - 3 < p[:, 0].min() and p[:, 0].max() < x1 + 3 and y0 - 9 < p[:, 1].min() and p[:, 1].max() < y1 + 9
        major = lambda p, axis: 2.9 < length(p, axis) < 3.2 and length(p, 1 - axis) < 1e-6 and inside(p)
        decades = sorted({round(p[0, 0], 4) for p in black if major(p, 1) and abs(p[:, 1].min() - y0) < 0.2})
        ticks = sorted({round(p[0, 1], 4) for p in black if major(p, 0) and abs(p[:, 0].min() - x0) < 0.2 and y0 - 0.2 < p[0, 1] < y1 + 0.2})
        figure, coupling, quantity, values = panel
        to_x, to_y = np.polyfit(decades, (-1, 0, 1, 2), 1), np.polyfit(ticks, values, 1)
        for color, width, p in lines:
            if not inside(p):
                continue
            row = {"figure": figure, "coupling": coupling, "quantity": quantity}
            mass, value = 10 ** np.polyval(to_x, p[:, 0]), np.polyval(to_y, p[:, 1])
            stage = next((name for start, name in STAGES.items() if color.startswith(start)), None)
            if stage and width == 0.9 and len(p) > 5:
                bars = [q for c, w, q in lines if c == color and w == 0.6 and len(q) == 2 and length(q, 0) < 1e-6 and inside(q)]
                for x, m, v in zip(p[:, 0], mass, value):
                    bar, = (q for q in bars if abs(q[0, 0] - x) < 0.01)
                    middle = np.polyval(to_y, bar[:, 1].mean())
                    error = length(bar, 1) / 2 * to_y[0]
                    if abs(middle - v) > 0.002:
                        raise RuntimeError(f"error bar at m={m} of {figure} is not centred")
                    measured.append(row | {"stage": stage, "m": f"{m:.5g}", "value": f"{v:.4f}", "error": f"{error:.4f}"})
            elif color.startswith("rgb(4.3") and width == 1.3 and len(p) > 5:
                exact += [row | {"m": f"{m:.5g}", "value": f"{v:.4f}"} for m, v in zip(mass, value)]
    return measured, exact


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--output", type=Path, default=Path("data"))
    args = parser.parse_args()
    tables = {"measured.csv": [], "published_exact.csv": []}
    for name, panels in PANELS.items():
        pdf = args.folder / name
        if hashlib.sha256(pdf.read_bytes()).hexdigest() != SOURCES[name]:
            raise RuntimeError(f"{name} is not the file of version 1")
        for table, rows in zip(tables.values(), read(pdf, panels)):
            table += rows
    for name, rows in tables.items():
        write(args.output / name, rows)


if __name__ == "__main__":
    main()
