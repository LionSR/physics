"""Published lines of arXiv:2510.26845v3, Figs. 18 to 21, read from their vector graphics: data/published_lines.csv.

    python code/regenerate/published_lines.py <folder with the arXiv source>

Every figure shows one lattice size and one flux, with one panel for each of 24 times and one
color for each interaction. The script reads the error-mitigated curves with their shaded
bands (68% regions according to the paper), the tensor-network curves and the raw
markers. It needs `pdftocairo` and `pdftotext` from Poppler. The source is available at
https://arxiv.org/e-print/2510.26845v3 (tar archive).
"""

import re
import subprocess
import sys
from pathlib import Path

import numpy as np

from common import Clock, compare, finish

FIGURES = "figures/experimental_results/all_experimental_setups/upper_and_lower_distance_2_hole_w_singlets"
# The three plot colors in percent of red, green and blue.
INTERACTION = {(25, 1, 62): 0, (72, 19, 54): 4, (97, 59, 25): 8}
NUMBER = re.compile(r"-?\d+\.?\d*(?:e-?\d+)?")


def command(*args):
    return subprocess.run(args, capture_output=True, text=True, check=True).stdout


def interaction(color):
    percent = re.findall(r"([\d.]+)%", color or "")
    return INTERACTION.get(tuple(round(float(c)) for c in percent)) if len(percent) == 3 else None


def drawing(pdf):
    """All paths of a figure as (attributes, points), in page coordinates."""
    svg = command("pdftocairo", "-svg", pdf, "-")
    for tag in re.findall(r"<path([^>]*)>", svg[svg.index("</defs>") :]):
        attributes = dict(re.findall(r'([\w-]+)="([^"]*)"', tag))
        if "clip-rule" in attributes:
            continue
        points = np.array(NUMBER.findall(attributes["d"]), dtype=float).reshape(-1, 2)
        if "transform" in attributes:
            m = np.array(NUMBER.findall(attributes["transform"]), dtype=float).reshape(3, 2)
            points = points @ m[:2] + m[2]
        yield attributes, points


def words(pdf):
    """Text of a figure as (x center, y center, string)."""
    box = r'<word xMin="([\d.]+)" yMin="([\d.]+)" xMax="([\d.]+)" yMax="([\d.]+)">([^<]*)</word>'
    for x0, y0, x1, y1, text in re.findall(box, command("pdftotext", "-bbox", pdf, "-")):
        yield (float(x0) + float(x1)) / 2, (float(y0) + float(y1)) / 2, text


def band(points, x):
    """Lower and upper edge of a shaded polygon at the positions `x`."""
    edges = []
    for a, b in zip(points, np.roll(points, -1, axis=0), strict=True):
        if abs(a[0] - b[0]) > 1e-6:
            a, b = sorted((a, b), key=lambda p: p[0])
            edges.append(np.interp(x, [a[0], b[0]], [a[1], b[1]], left=np.nan, right=np.nan))
    return np.nanmin(edges, axis=0), np.nanmax(edges, axis=0)


def panels(pdf, size):
    """Every curve of a figure as (time, U, series, distances, values, upper edge of a band)."""
    paths, text = list(drawing(pdf)), list(words(pdf))
    distances = np.arange(3, 2 * size - 1)
    for a, frame in paths:
        (left, top), (right, bottom) = frame.min(0), frame.max(0)
        if not a.get("fill", "").startswith("rgb(100%") or "stroke" in a or not 40 < right - left < 130:
            continue
        # The vertical scale follows from the tick marks and their labels.
        ticks = sorted(
            {
                round(p[0, 1], 3)
                for b, p in paths
                if b.get("stroke", "").startswith("rgb(0%")
                and len(p) == 2
                and np.ptp(p[:, 1]) < 1e-3
                and left - 6 < p[:, 0].min() < left - 0.5
                and p[:, 0].max() < left + 0.6
                and top - 1 < p[0, 1] < bottom + 1
            }
        )
        labels = [
            (y, float(t))
            for x, y, t in text
            if re.fullmatch(r"0\.\d{2,3}", t) and left - 30 < x < left and top - 4 < y < bottom + 4
        ]
        time = [float(t) for x, y, t in text if re.fullmatch(r"\d\.\d+", t) and left < x < right and top - 16 < y < top]
        if len(labels) < 2 or len(time) != 1:
            continue
        at = [min(ticks, key=lambda z, y=y: abs(z - y)) for y, _ in labels]
        scale = np.polyfit(at, [v for _, v in labels], 1)
        assert np.abs(np.polyval(scale, at) - [v for _, v in labels]).max() < 1e-4

        inside = [
            (b, p)
            for b, p in paths
            if len(p) > 2
            and p[:, 0].min() > left - 1
            and p[:, 0].max() < right + 1
            and p[:, 1].min() > top - 8
            and p[:, 1].max() < bottom + 8
        ]
        curves = [
            (b, p)
            for b, p in inside
            if b.get("fill") == "none"
            and interaction(b.get("stroke")) is not None
            and np.all(np.diff(p[:, 0]) > 3)
            and np.ptp(p[:, 0]) > 0.75 * (right - left)
        ]
        x = np.linspace(curves[0][1][0, 0], curves[0][1][-1, 0], len(distances))
        for b, p in curves:
            series = "tensor_network" if "stroke-dasharray" in b else "mitigated"
            yield time[0], interaction(b["stroke"]), series, distances, np.polyval(scale, np.interp(x, *p.T)), None
        for b, p in inside:
            U = interaction(b.get("fill"))
            if U is None:
                continue
            if np.ptp(p[:, 0]) > 0.75 * (right - left):
                low, high = band(p, x)  # page coordinates grow downwards
                yield time[0], U, "band", distances, np.polyval(scale, high), np.polyval(scale, low)
            elif np.ptp(p[:, 0]) < 4 and b.get("fill-opacity", "1") == "1" and len(p) == 5:
                center = (p.min(0) + p.max(0)) / 2
                k = np.abs(x - center[0]).argmin()
                if abs(x[k] - center[0]) < 0.5:
                    yield time[0], U, "raw", distances[[k]], np.polyval(scale, center[[1]]), None


def main(source):
    clock, rows = Clock(), {}
    for size in (5, 6):
        for flux, name in (("0", "0.0"), ("pi", "0.5")):
            (pdf,) = Path(source, FIGURES, f"{size}x{size}").glob(f"V2_hd*phi_{name}_*.pdf")
            for time, U, series, distances, value, upper in panels(pdf, size):
                for k, M in enumerate(distances):
                    if series == "band":
                        row = rows.setdefault((size, flux, U, time, int(M), "mitigated"), {})
                        row |= {"lower": value[k], "upper": upper[k]}
                    else:
                        rows.setdefault((size, flux, U, time, int(M), series), {})["value"] = value[k]
    key = ("size", "flux", "U", "time", "distance", "series")
    table = [
        dict(zip(key, k, strict=True)) | {c: float(v[c]) if c in v else None for c in ("value", "lower", "upper")}
        for k, v in sorted(rows.items())
    ]
    finish(
        compare("published_lines.csv", table, key, dict.fromkeys(("value", "lower", "upper"), 2e-5), digits=5), clock
    )


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
