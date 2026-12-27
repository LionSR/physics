"""Write data/published_figures.csv from six vector graphics in the source files of arXiv:2312.14156v1.

usage: figure_values.py SI_2.pdf SI_3.pdf SI_6.pdf SI_10.pdf SI_13.pdf SI_Ly4_tau1.24_v0.pdf output-folder

data/README.md says where the files are. Needs pdftocairo from Poppler.

  Fig. S2  (SI_6.pdf)   measured spin correlations between neighbours against the doping
  Fig. S4  (SI_2.pdf)   density of doubly occupied sites (a) and imbalance between the chains (b) against the potential offset. Only the offset of the experiment is kept.
  Fig. S5a (SI_3.pdf)   number of images for every number of empty sites, given as the doping of 109 sites
  Fig. S7b (SI_10.pdf)  offset that the authors subtract from the hole correlations
  Fig. S11 (SI_13.pdf)  simulation of the authors on 8 x 3 sites: hole density, map of the correlations, and correlations against the temperature
  Fig. S10 (SI_Ly4_tau1.24_v0.pdf)  simulation of the authors on 8 x 4 sites with one hole in every chain: hole density

Points and error bars are read from their coordinates, the maps from their colours, which are those of the colour map RdBu_r of matplotlib with 256 steps.
The coordinates of the marks of the axes are written below. They belong to the versions of the files with the checksums.
"""
import csv
import re
import subprocess
import sys
from hashlib import sha256
from pathlib import Path

import matplotlib
import numpy as np

CHECKSUMS = ("2dc9d899682b91ba6807ca6a07612fde52b43bd13f168102287c4d602096893a", "170e9e5005896f5f505cc183f46d1b89318e9cea1635f8b57417a592c0930d9c",
             "e95370aecf26338f07ff51564cc08a42ab3fa684789c78b9b0b60d3e3dc89f68", "4d112a339fd163844c7be695221e4dd6306080ffed3ea4d2d034103f50a840b3",
             "245de4e1798fb4064b4d0db4d1bd8e03bf77eb99a3777a88528709adeb406403", "592ace99141ccd1d6c99be78371f6e73fa021c413595591c94a69366dd532cd3")
# For every panel two marks of the horizontal and two of the vertical axis: (coordinate, value).
SCAN = {"S4a": ("doubly occupied sites", (((30.305, 0.0), (91.668, 4.0)), ((72.699, 0.0), (14.309, 0.06)))),
        "S4b": ("imbalance", (((153.531, 0.0), (214.895, 4.0)), ((68.562, 0.0), (13.418, 0.4))))}
IMAGES = ((42.273, 0.1), (102.438, 0.3)), ((72.699, 0.0), (11.270, 1000.0))
SPINS = {(1, 0): (((34.547, 0.10), (96.590, 0.25)), ((8.387, -0.025), (74.562, -0.125))),
         (0, 1): (((156.051, 0.10), (218.094, 0.25)), ((8.387, -0.1), (68.547, -0.3)))}
OFFSET = ((158.730, 0.15), (222.855, 0.25)), ((66.441, 0.0), (17.742, 0.10))
CURVES = ((159.727, 0.25), (239.570, 1.0)), ((76.141, 0.0), (23.277, 0.4))
POTENTIAL = 2.8          # kHz, offset of the experiment, the black line of Fig. S4
TEMPERATURES = (0.25, 0.3, 0.35, 0.41, 0.5, 0.6, 0.75, 1.0)
HEAD = ["figure", "kind", "quantity", "doping", "T/tx", "dx", "dy", "value", "error"]


def numbers(text):
    return np.array(re.findall(r"-?\d+\.?\d*", text), float)


def shapes(path):
    """Fill and line colour in units of 1%, line width, points, exact colour of the filling and parts of the outline of every shape of the graphic."""
    svg = subprocess.run(["pdftocairo", "-svg", path, "-"], capture_output=True, check=True, text=True).stdout
    for tag in re.findall(r"<path ([^>]*)/>", svg):
        a = dict(re.findall(r'([\w-]+)="([^"]*)"', tag))
        m = numbers(a.get("transform", "matrix(1, 0, 0, 1, 0, 0)"))
        parts = [(kind, numbers(p).reshape(-1, 2) @ m[:4].reshape(2, 2) + m[4:]) for kind, p in re.findall(r"([MLC])([^MLCZ]*)", a.get("d", ""))]
        xy = np.concatenate([p for _, p in parts] or [np.zeros((0, 2))])
        if len(xy) < 2:
            continue
        fill, line = (tuple(round(float(v)) for v in re.findall(r"([\d.]+)%", a.get(k, ""))) for k in ("fill", "stroke"))
        yield fill, line, float(a.get("stroke-width", 0)), xy, numbers(a.get("fill", "")) / 100, parts


def scale(marks, x):
    (a, u), (b, v) = marks
    return u + (x - a) * (v - u) / (b - a)


def bars(path, panel, colour):
    """Middle and half length of the vertical error bars with one colour in a panel."""
    for _, line, width, xy, *_ in shapes(path):
        if line == colour and width == 0.8 and len(xy) == 2 and xy[0, 0] == xy[1, 0]:
            ends = sorted(scale(panel[1], xy[:, 1]))
            yield scale(panel[0], xy[0, 0]), sum(ends) / 2, (ends[1] - ends[0]) / 2


def spins(path):
    for d, panel in SPINS.items():
        for doping, value, error in sorted(bars(path, panel, (47, 47, 47))):
            if 0.1 < doping < 0.27:          # the other panel is far outside
                yield ["S2", "measured", "spins", doping, "", *d, value, error]


def scan(path):
    for figure, (quantity, panel) in SCAN.items():
        found = [(value, error) for x, value, error in bars(path, panel, (35, 50, 35)) if abs(x - POTENTIAL) < 0.02]
        assert len(found) == 1
        yield [figure, "measured", quantity, "", "", "", "", *found[0]]


def images(path):
    """The outlines of the bars in the left panel. Their heights are whole numbers to 0.1."""
    for _, line, width, xy, *_ in shapes(path):
        if line == (0, 0, 0) and width == 0.5 and len(xy) == 5 and xy[:, 0].max() < 118:
            yield ["S5a", "measured", "images", scale(IMAGES[0], xy[:, 0].min() / 2 + xy[:, 0].max() / 2), "", "", "", float(round(scale(IMAGES[1], xy[:, 1].min()))), ""]


def offset(path):
    """The markers, because the error bars are shorter than the size of the markers."""
    for fill, line, _, xy, *_ in shapes(path):
        if fill == (84, 84, 84) and line == (47, 47, 47):
            x, y = (xy.min(0) + xy.max(0)) / 2
            yield ["S7b", "measured", "offset", scale(OFFSET[0], x), "", "", "", -scale(OFFSET[1], y), ""]


def simulation(path):
    steps, squares, lines = matplotlib.colormaps["RdBu_r"](np.arange(256))[:, :3], {}, []
    for _, line, width, xy, colour, outline in shapes(path):
        size, middle = np.ptp(xy, axis=0), (xy.min(0) + xy.max(0)) / 2
        if len(colour) == 3 and len(xy) in (4, 5) and 3 < size[0] < 12 and abs(size[0] - size[1]) < 0.1:
            error = abs(steps - colour).sum(1)
            if error.min() < 1e-3:
                squares.setdefault(round(size[0], 1), []).append((*middle, (error.argmin() + 0.5) / 256, error.argmin()))
        if width == 0.7 and len(xy) > 20:
            lines.append((line, dense(outline)))
    small, large = sorted(squares)
    x, y = (np.unique([round(s[k]) for s in squares[large]]) for k in (0, 1))
    assert (len(x), len(y)) == (8, 3)
    for s in sorted(squares[large], key=lambda s: (-s[1], s[0])):
        yield ["S11a", "simulation", "density", 0.25, 0.41, abs(x - s[0]).argmin(), 2 - abs(y - s[1]).argmin(), 0.4 * s[2], 0.2 / 256]
    x, y = (sorted({round(s[k], 1) for s in squares[small]}) for k in (0, 1))
    means = {}
    for s in squares[small]:
        dx, dy = (abs(int(np.argmin(np.abs(np.array(a) - v))) - len(a) // 2) for a, v in ((x, s[0]), (y, s[1])))
        means.setdefault((dx, dy), []).append((-0.2 + 0.4 * s[2], s[3]))
    for (dx, dy), found in sorted(means.items(), key=lambda m: m[0][::-1]):
        if (dx, dy) != (0, 0) and not any(k in (0, 255) for _, k in found):          # the ends of the colour bar are only limits
            yield ["S11b", "simulation", "holes", 0.25, 0.41, dx, dy, np.mean([v for v, _ in found]), 0.2 / 256]
    yield from curves(lines)


def one_hole(path):
    """The figure has no scale for the density. The lower edge of every grey shape is taken as zero, and its eight heights add up to one hole."""
    found = []
    for fill, _, _, xy, *_ in shapes(path):
        if fill == (66, 66, 66):
            position = np.round(xy[:, 0])
            height = np.array([xy[:, 1].max() - xy[position == x, 1].min() for x in np.unique(position)])
            found.append(height / height.sum())
    assert np.shape(found) == (4, 8)
    for dy, chain in enumerate(found[::-1]):
        for dx, value in enumerate(chain):
            yield ["S10", "simulation", "density", 0.125, 0.4, dx, dy, float(value), ""]


def dense(outline):
    """Many points on a curve that is given as straight lines and cubic splines."""
    points = []
    for kind, xy in outline:
        if kind == "C":
            s = np.linspace(0, 1, 101)[1:, None]
            points += list((1 - s) ** 3 * points[-1] + 3 * s * (1 - s) ** 2 * xy[0] + 3 * s**2 * (1 - s) * xy[1] + s**3 * xy[2])
        else:
            points += list(xy)
    return np.array(points)


def curves(lines):
    """Red: neighbouring chains, blue: chains at the distance two. The upper curve of each colour belongs to the doping 0.125."""
    for dy, red in ((1, True), (2, False)):
        found = []
        for line, xy in lines:
            if (line[0] > line[2]) == red:
                found.append((scale(CURVES[0], xy[:, 0]), scale(CURVES[1], xy[:, 1])))
        assert len(found) == 2
        found.sort(key=lambda c: -np.interp(0.5, *(v[np.argsort(c[0])] for v in c)))
        for doping, (T, value) in zip((0.125, 0.25), found, strict=True):
            order = np.argsort(T)
            for t in TEMPERATURES:
                if T.min() - 1e-3 < t < T.max() + 1e-3:
                    yield ["S11c", "simulation", "holes", doping, t, 0, dy, np.interp(t, T[order], value[order]), ""]


def main(files, target):
    for path, checksum in zip(files, CHECKSUMS, strict=True):
        if sha256(path.read_bytes()).hexdigest() != checksum:
            raise SystemExit(f"{path.name} is not the version that was used here")
    table = [*spins(files[2]), *scan(files[0]), *images(files[1]), *offset(files[3]), *simulation(files[4]), *one_hole(files[5])]
    target.mkdir(parents=True, exist_ok=True)
    with open(target / "published_figures.csv", "w", newline="", encoding="utf-8") as f:
        csv.writer(f, lineterminator="\n").writerows([HEAD, *([f"{x:.4f}" if isinstance(x, float) and k != 4 else x for k, x in enumerate(r)] for r in table)])
    print("wrote", target / "published_figures.csv", len(table), "rows")


if __name__ == "__main__":
    main([Path(p) for p in sys.argv[1:7]], Path(sys.argv[7]))
