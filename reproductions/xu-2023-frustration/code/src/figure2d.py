"""Read the structure factors of Fig. 2d from the vector graphics of the paper: measured points, their error bars and the simulation.

usage: python -I figure2d.py fig2_v2.12.pdf data/published_cuts.csv

The file is part of the source of arXiv:2212.13983v2. The script needs only the standard library. It reads the drawing commands and
runs nothing from the file.
"""
import argparse
import csv
import re
import zlib
from hashlib import sha256
from pathlib import Path

CHECKSUM = "3124d0e227ec178ca2130799800f8dbc5f8d11fe8765798ec54cdbdea6bd80df"
PAGE = 19
"""Number of the object with the drawing commands of the page."""
ZERO = 26.248
"""Height of the value zero on the page, in points."""
LATTICES = {
    0.0265: dict(left=412.48, color="0.231 0.059 0.439", band=33, tick=(81.0229, 4.5)),
    0.97: dict(left=467.2, color="0.871 0.286 0.408", band=34, tick=(91.7701, 1.5)),
}
"""For both panels: left end of the momentum axis, colour of the points, object with the band, height and value of the highest tick."""
STEP, RADIUS = 50.4 / 32, 1.4
"""Distance between neighbouring momenta and radius of the points on the page."""
MOVE = r"q 1 0 0 1 (\S+) (\S+) cm\n0 0 m\n"


def stream(pdf, number):
    """Content of an object of the file."""
    head, _, body = re.search(rb"[\r\n]%d 0 obj(.*?)endobj" % number, pdf, re.S)[1].partition(b"stream")
    body = body.lstrip(b"\r\n").rpartition(b"endstream")[0]
    return (zlib.decompress(body) if b"FlateDecode" in head else body).decode("latin1")


def panel(pdf, left, color, band, tick):
    """Rows for the 33 momenta: position from 0 to 1, measured value, its error, and the lower and upper edge of the simulation."""
    def value(height):
        return (height - ZERO) * tick[1] / (tick[0] - ZERO)

    page = stream(pdf, PAGE)
    # The path of a circle starts at its lowest point, and its first control point lies 0.371 to the right.
    circles = {round((float(x) - left) / STEP): float(y) + RADIUS for x, y in re.findall(color + r" rg\n" + MOVE + r"0\.371 0 ", page)}
    lines = [tuple(map(float, line)) for line in re.findall(MOVE + r"0 (\S+) l\n(?:h\n)?S\n", page)]
    outline = stream(pdf, band)
    x0, y0 = map(float, re.search(MOVE, outline).groups())
    edges = {}
    for dx, dy in re.findall(r"(\S+) (\S+) [ml]\n", outline):
        edges.setdefault(round((x0 + float(dx) - left) / STEP), []).append(value(y0 + float(dy)))
    rows = []
    for k in range(33):
        # An error bar is a vertical line with the point in its middle. The ticks of the axes are not centred on a point.
        length, = {abs(dy) for x, y, dy in lines if abs(x - left - k * STEP) < 0.01 and abs(y + dy / 2 - circles[k]) < 0.01}
        rows.append((k / 32, value(circles[k]), value(ZERO + length / 2), min(edges[k]), max(edges[k])))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("figure", type=Path, help="fig2_v2.12.pdf from the source of the paper")
    parser.add_argument("output", type=Path, help="table to write, for example data/published_cuts.csv")
    options = parser.parse_args()
    pdf = options.figure.read_bytes()
    if sha256(pdf).hexdigest() != CHECKSUM:
        raise SystemExit("The file is not the version of Fig. 2 that was used here.")
    with open(options.output, "w", newline="", encoding="utf-8") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(("tp", "z", "value", "error", "simulation_low", "simulation_high"))
        for tp, settings in LATTICES.items():
            out.writerows((tp, z, *(f"{v:.4f}" for v in values)) for z, *values in panel(pdf, **settings))
    print(f"wrote {33 * len(LATTICES)} rows to {options.output}")


if __name__ == "__main__":
    main()
