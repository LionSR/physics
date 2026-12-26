"""Read the measured points and the published curves from the vector graphics of arXiv:2110.03227v3.

usage: read_figures.py <folder with the unpacked source of the paper> [--output data]

The source is on https://arxiv.org/e-print/2110.03227v3 (licence CC BY 4.0). It is not part of this folder. The program needs numpy
and pypdf. It checks the checksum of every figure and the positions of all major ticks, converts the coordinates of the drawing with
the ticks, and writes five tables.
"""
import argparse
import csv
import hashlib
from pathlib import Path

import numpy as np
from pypdf import PdfReader
from pypdf.generic import ContentStream

SHA256 = {
    "Fig2": "ef61fc605343f75e301a3368e080d903cfb29c95ab6d4f989592e3a8e22da6fc",
    "Fig3": "70f9862a421e9f8b41efbded19dffb59daf3ed7e7c4bf49114b5716c122acad5",
    "FigS_2F": "bf8443250b1d17465a0c7eb2cbd51801932da4bec8fd2664832f5e38f1b29c3f",
    "FigS_Adiabatic": "ac46586b115ff123ee736273eb33edcc9e966e91f8ccbbbf9ef1d6a6f5412e3b",
    "FigS_DMRG": "a7edf97ed2816b65cbc69a95679f1da0e9ef52595cc612986657bf8be999078c",
    "FigS_cutoff": "522c0529bb4bf7eee03bab74fd14473913428991e8178c3adfbe16fdd79c720f",
    "FigS_FitSpacing": "542f46749ecaac08aa250838684553346a884df97219b35d0858044ee51a067c",
}
# Panel: file, left and lower side of the frame, and for x and y the first and the last major tick, their values and the number of steps.
AXES = {
    "2a": ("Fig2", (15.674, 87.391), (15.674, 112.718, 0, 6, 6), (87.391, 147.367, 0, 0.5, 5)),
    "2b": ("Fig2", (128.246, 87.391), (128.246, 225.290, 0, 6, 6), (87.391, 147.367, 0, 0.5, 5)),
    "2c": ("Fig2", (241.845, 87.391), (241.845, 338.890, 0, 6, 6), (87.391, 147.367, 0, 0.5, 5)),
    "2d": ("Fig2", (15.644, 13.265), (15.644, 112.688, 0, 6, 6), (13.265, 73.242, 0, 0.5, 5)),
    "2e": ("Fig2", (128.428, 13.265), (128.428, 225.473, 0, 6, 6), (13.265, 73.242, 0, 0.5, 5)),
    "2f": ("Fig2", (243.626, 14.272), (243.626, 332.351, 0, 1.4, 7), (14.272, 73.024, 0, 1, 5)),
    "3a": ("Fig3", (20.957, 167.315), (20.957, 108.662, 0, 400, 4), (167.315, 221.520, -1, 1, 4)),
    "3b": ("Fig3", (129.198, 167.365), (129.198, 218.806, 0, 400, 4), (167.365, 219.054, 0, 1.4, 7)),
    "3c": ("Fig3", (245.672, 168.556), (245.672, 333.059, 0, 400, 4), (168.556, 213.563, 0, 0.2, 4)),
    "3d": ("Fig3", (21.146, 92.346), (21.146, 108.851, 0, 400, 4), (92.346, 146.550, -1, 1, 4)),
    "3e": ("Fig3", (135.628, 92.178), (135.628, 223.334, 0, 400, 4), (92.178, 146.383, -1, 1, 4)),
    "3f": ("Fig3", (243.504, 91.318), (243.504, 333.945, 0, 400, 4), (91.318, 142.132, 0, 5, 5)),
    "3g": ("Fig3", (20.830, 17.870), (20.830, 107.896, 0, 400, 4), (17.870, 63.992, 0, 1.5, 3)),
    "3h": ("Fig3", (137.143, 18.456), (137.143, 222.799, 0, 400, 4), (18.456, 69.849, -1, 1, 4)),
    "3i": ("Fig3", (248.082, 20.426), (248.082, 331.650, 0, 400, 4), (20.426, 70.566, -1, 1, 4)),
    "S2a": ("FigS_FitSpacing", (33.946, 153.839), (45.459, 279.833, 2.343, 2.463, 6), (157.434, 312.295, 0, 6, 6)),
    "S5a": ("FigS_DMRG", (19.194, 101.443), (22.981, 112.947, 0.2, 1.6, 7), (102.718, 160.176, 0, 1.4, 7)),
    "S5d": ("FigS_DMRG", (20.023, 18.602), (23.833, 114.333, 0.2, 1.6, 7), (19.885, 76.243, 0, 1.4, 7)),
    "S6a": ("FigS_2F", (17.506, 90.572), (17.506, 104.013, 0, 1.4, 7), (90.572, 147.855, 0, 1, 5)),
    "S6b": ("FigS_2F", (131.941, 90.572), (131.941, 211.386, 0, 1.2, 6), (90.572, 147.855, 0, 1, 5)),
    "S6c": ("FigS_2F", (246.125, 90.572), (246.125, 331.681, 0, 1.2, 6), (90.572, 147.855, 0, 1, 5)),
    "S6d": ("FigS_2F", (65.936, 14.474), (65.936, 144.483, 0, 1, 5), (14.474, 71.757, 0, 1, 5)),
    "S6e": ("FigS_2F", (202.880, 14.474), (202.880, 281.427, 0, 1, 5), (14.474, 71.757, 0, 1, 5)),
    "S7a": ("FigS_Adiabatic", (25.448, 143.186), (28.308, 78.223, 0, 4, 4), (146.538, 229.781, -1, 0, 5)),
    "S7b": ("FigS_Adiabatic", (194.403, 144.833), (197.210, 248.866, 0, 4, 4), (144.918, 228.978, -1, -0.6, 4)),
    "S7c": ("FigS_Adiabatic", (29.411, 19.390), (32.140, 82.695, 0, 4, 4), (22.383, 101.516, -1, -0.7, 6)),
    "S7d": ("FigS_Adiabatic", (198.367, 19.429), (201.095, 252.890, 0, 4, 4), (22.268, 102.938, -1, -0.7, 6)),
    "S8a": ("FigS_cutoff", (30.733, 24.573), (33.451, 163.891, 0, 500, 5), (39.668, 115.155, 0, 1, 5)),
    "S8b": ("FigS_cutoff", (198.835, 23.894), (201.572, 332.949, 0, 500, 5), (39.098, 115.126, 0, 1, 5)),
}
RED, BLUE, BLACK, GREY = (0.0, 0.993, 1.0, 0.0), (1.0, 0.965, 0.0, 0.017), (0.0, 0.0, 0.0), (0.518, 0.433, 0.433, 0.077)
PAIRS = {"2a": "5-6", "2b": "4-6", "2c": "4-7", "2d": "3-7", "2e": "3-8"}
SIZES = {2: RED, 6: (0.0, 0.615, 1.0, 0.0), 10: (0.884, 0.769, 0.0, 0.0), 14: (0.75, 0.679, 0.671, 0.901), 16: (0.609, 1.0, 0.136, 0.033)}
SIZES_S6 = {"S6a": (2, (1.0, 0.0, 0.0)), "S6b": (6, (1.0, 0.502, 0.0)), "S6c": (10, (0.0, 0.0, 0.667)), "S6d": (14, BLACK), "S6e": (16, (0.502, 0.0, 0.502))}
SIZES_S5 = {BLACK: 2, (0.0, 0.0, 1.0): 6, (1.0, 0.5, 0.0): 8, (0.5, 0.0, 0.5): 10, (1.0, 0.0, 0.0): 16, (0.0, 0.667, 0.667): 20, (0.667, 0.0, 0.0): 24, (0.6, 0.4, 0.2): 30}
SPINS = {"3a": (2, "1", 2, 7), "3d": (4, "1", 1, 6), "3e": (4, "2", 1, 6), "3h": (16, "1", 1, 6), "3i": (16, "8", 1, 6)}
CURVES = {"3a": "sz_edge", "3b": "S_bits", "3c": "n_loc_edge", "3d": "sz_edge", "3e": "sz_mid", "3f": "S_bits", "3g": "n_loc_mid"}
CUTOFFS = {(0.0, 0.0, 1.0): 6, (1.0, 0.0, 0.0): 8, BLACK: 10}


def paths(file):
    """Every painted subpath of a one-page PDF: points on the page, commands, colours and line width."""
    reader = PdfReader(file)
    page = reader.pages[0]
    out = []

    def matrix(v):
        a, b, c, d, e, f = map(float, v)
        return np.array([[a, b, 0], [c, d, 0], [e, f, 1]])

    def run(stream, resources, position, state):
        stack, subpaths, state = [], [], dict(state)
        for args, op in ContentStream(stream, reader).operations:
            op = op.decode() if isinstance(op, bytes) else op
            if op == "q":
                stack.append((position.copy(), dict(state)))
            elif op == "Q":
                position, state = stack.pop()
            elif op == "cm":
                position = matrix(args) @ position
            elif op in ("RG", "G", "K", "SC", "SCN"):
                state["stroke"] = tuple(round(float(x), 3) if not str(x).startswith("/") else str(x) for x in args)
            elif op in ("rg", "g", "k", "sc", "scn"):
                state["fill"] = tuple(round(float(x), 3) if not str(x).startswith("/") else str(x) for x in args)
            elif op == "m":
                subpaths.append([("m", [float(x) for x in args])])
            elif op in ("l", "c", "v", "y"):
                subpaths[-1].append((op, [float(x) for x in args]))
            elif op == "h" and subpaths:
                subpaths[-1].append(("h", []))
            elif op == "re":
                x, y, w, h = map(float, args)
                subpaths.append([("m", [x, y]), ("l", [x + w, y]), ("l", [x + w, y + h]), ("l", [x, y + h]), ("h", [])])
            elif op in ("S", "s", "f", "F", "f*", "B", "B*", "b", "b*", "n"):
                for sub in subpaths if op != "n" else ():
                    points = np.array([p for _, a in sub for p in zip(a[::2], a[1::2])])
                    out.append({
                        "xy": (np.c_[points, np.ones(len(points))] @ position)[:, :2], "commands": "".join(c for c, _ in sub), "op": op,
                        "stroke": state.get("stroke") if op not in ("f", "F", "f*") else None, "fill": state.get("fill") if op not in ("S", "s") else None,
                    })
                subpaths = []
            elif op == "Do":
                form = resources["/XObject"][args[0]].get_object()
                if form["/Subtype"] == "/Form":
                    inner = matrix(form["/Matrix"]) if "/Matrix" in form else np.eye(3)
                    run(form, form.get("/Resources", resources), inner @ position, state)

    run(page.get_contents(), page["/Resources"], np.eye(3), {})
    return out


class Panel:
    """One panel of a figure: its drawing, and the conversion from the page to the units of the axes."""

    def __init__(self, name, drawings):
        file, self.corner, self.x, self.y = AXES[name]
        self.name, self.all = name, drawings[file]
        boxes = np.array([(*p["xy"].min(0), *p["xy"].max(0)) for p in self.all if len(p["commands"]) <= 5])
        near = np.abs(boxes[:, :2] - self.corner).max(1) < 0.4  # the lower and the left line of the frame start in this corner
        self.end = boxes[near, 2:].max(0)
        self.inside = [p for p in self.all if (p["xy"].min(0) > np.array(self.corner) - 1.5).all() and (p["xy"].max(0) < self.end + 1.5).all()]
        self.short = boxes

    def __call__(self, points):
        """Page coordinates to units of the axes."""
        points = np.atleast_2d(points)
        return np.stack([v0 + (points[:, k] - p0) / (p1 - p0) * (v1 - v0) for k, (p0, p1, v0, v1, _) in enumerate((self.x, self.y))], axis=1)

    def scale(self, k):
        """Units of an axis per point on the page."""
        p0, p1, v0, v1, _ = (self.x, self.y)[k]
        return (v1 - v0) / (p1 - p0)

    def tick_error(self):
        """Largest distance, in points, between an expected major tick and the closest short line at the side of the frame."""
        middle, size = (self.short[:, :2] + self.short[:, 2:]) / 2, self.short[:, 2:] - self.short[:, :2]
        worst = 0
        for k, (p0, p1, _, _, steps) in enumerate((self.x, self.y)):
            tick = (size[:, k] < 0.6) & (size[:, 1 - k] > 0.7) & (size[:, 1 - k] < 5) & (abs(self.short[:, 1 - k] - self.corner[1 - k]) < 0.4)
            worst = max(worst, *(np.abs(middle[tick, k] - p).min() for p in np.linspace(p0, p1, steps + 1)))
        return worst

    def markers(self, colour):
        """Centres of the filled circles."""
        boxes = {tuple(((p["xy"].min(0) + p["xy"].max(0)) / 2).round(3)) for p in self.inside if p["fill"] == colour and p["op"] == "f*" and p["commands"].count("c") >= 4}
        return np.array(sorted(boxes))

    def stroked_points(self, colour):
        """Markers with error bars that consist of two strokes, one up and one down from the centre of the marker."""
        bars = [p["xy"][np.argsort(p["xy"][:, 1])] for p in self.inside if p["stroke"] == colour and p["commands"] == "ml" and np.ptp(p["xy"][:, 0]) < 1e-3]
        rows = []
        for x, y in self.markers(colour):
            up = [b[1, 1] - y for b in bars if abs(b[0, 0] - x) < 0.02 and abs(b[0, 1] - y) < 0.02]
            down = [y - b[0, 1] for b in bars if abs(b[0, 0] - x) < 0.02 and abs(b[1, 1] - y) < 0.02]
            if not up:  # legend, or a marker outside the frame without an error bar
                continue
            clipped = not down or y - down[0] < self.y[0] + 0.02
            assert clipped or abs(up[0] - down[0]) < 0.01, f"unequal error bars in {self.name}"
            rows.append((*self((x, y))[0], up[0] * self.scale(1)))
        return np.array(rows)

    def filled_points(self, colour):
        """The same for Figs. 3 and S6, where the strokes are thin filled rectangles that can overlap by the width of the line."""
        boxes = [(*p["xy"].min(0), *p["xy"].max(0)) for p in self.inside if p["fill"] == colour and p["commands"].startswith("mlll") and len(p["commands"]) <= 5]
        rows, centres = [], self.markers(colour)
        for low, up in zip(boxes[:-1], boxes[1:]):
            overlap = (low[3] - up[1]) / 2
            if abs(low[0] - up[0]) < 2e-3 and abs(low[2] - up[2]) < 2e-3 and -0.002 < overlap < 0.13 and low[2] - low[0] < 0.25 and up[3] - low[1] > 0.5:
                x, y = (low[0] + low[2]) / 2, (low[3] + up[1]) / 2
                assert np.hypot(*(centres - (x, y)).T).min() < 0.05, f"error bar without a marker in {self.name}"
                rows.append((*self((x, y))[0], (up[3] - overlap - y) * self.scale(1)))
        return np.array(sorted(rows))

    def lines(self, colour):
        """Stroked lines that begin inside the frame, in units of the axes. Some of them run on beyond the frame."""
        low, start = np.array(self.corner) - 1.5, [(p, p["xy"].min(0)) for p in self.all if p["stroke"] == colour and len(p["commands"]) > 3]
        return [self(p["xy"]) for p, first in start if (first > low).all() and (first < self.end).all()]

    def outlined_curve(self, colour, times):
        """Middle of a line that is drawn as the outline of its stroke."""
        outlines = [flatten(p) for p in self.all if p["fill"] == colour and p["op"] == "f" and len(p["commands"]) > 20]
        outlines = [q for q in outlines if q[:, 0].min() > self.x[0] - 1 and q[:, 1].min() > self.y[0] - 1.5 and q[:, 1].max() < self.y[1] + 8 and q[:, 0].min() < self.x[1]]
        if self.name == "3g":  # the short pieces are the dashes of the line for the ion on the edge
            outlines = [q for q in outlines if np.ptp(q[:, 0]) > 3]
        values = []
        for x in self.x[0] + (self.x[1] - self.x[0]) * times / 400:
            hits = []
            for q in outlines:
                a, b = q, np.roll(q, -1, axis=0)
                hit = (a[:, 0] <= x) != (b[:, 0] <= x)
                hits.extend(a[hit, 1] + (x - a[hit, 0]) / (b[hit, 0] - a[hit, 0]) * (b[hit, 1] - a[hit, 1]))
            values.append(self((x, (min(hits) + max(hits)) / 2))[0, 1] if hits else np.nan)
        return np.array(values)


def flatten(path):
    """Polygon of a closed outline, with every Bezier segment divided into eight straight pieces."""
    xy, points, i, s = path["xy"], [], 0, np.linspace(0, 1, 9)[1:, None]
    for c in path["commands"]:
        if c in "ml":
            points.append(xy[i])
            i += 1
        elif c in "cvy":
            n = 3 if c == "c" else 2
            a, rest = points[-1], xy[i:i + n]
            b, c2, d = rest if c == "c" else (a, *rest) if c == "v" else (rest[0], rest[1], rest[1])
            i += n
            points.extend((1 - s) ** 3 * a + 3 * s * (1 - s) ** 2 * b + 3 * s**2 * (1 - s) * c2 + s**3 * d)
    return np.array(points)


def write(path, rows, digits=4):
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="", encoding="utf-8") as f:
        out = csv.DictWriter(f, fields, lineterminator="\n", restval="")
        out.writeheader()
        out.writerows({k: "" if v != v else f"{round(v, digits) + 0.0:.{digits}f}".rstrip("0").rstrip(".") if isinstance(v, float) else v for k, v in r.items()} for r in rows)
    print("wrote", path, len(rows), "rows")


def measured(panel):
    """Points of Figs. 2 and 3, and the points for 14 ions in Fig. S6(d), whose couplings differ from those of Fig. 2(f)."""
    rows = []
    for name, ions in PAIRS.items():
        rows += [{"figure": name, "n_ions": 10, "ions": ions, "g_khz": g, "quantity": "C", "value": v, "error": e} for g, v, e in panel[name].stroked_points(BLUE)]
    for n, colour in SIZES.items():
        points = np.unique(panel["2f"].stroked_points(colour).round(6), axis=0)  # one point for 16 ions is drawn twice
        rows += [{"figure": "2f", "n_ions": n, "ions": f"{n // 2}-{n // 2 + 1}", "g_over_gc": g, "quantity": "C_scaled", "value": v, "error": e} for g, v, e in points if g > 0.12]
    rows += [{"figure": "S6d", "n_ions": 14, "ions": "7-8", "g_over_gc": g, "quantity": "C_scaled", "value": v, "error": e} for g, v, e in panel["S6d"].filled_points(BLACK)]
    for name, (n, ion, weak, strong) in SPINS.items():
        for g, colour in ((weak, RED), (strong, BLUE)):
            rows += [{"figure": name, "n_ions": n, "ions": ion, "g_khz": float(g), "t_us": abs(round(t * 2) / 2), "quantity": "sz", "value": v, "error": e}
                     for t, v, e in panel[name].filled_points(colour)]
    order = ("figure", "n_ions", "ions", "g_khz", "g_over_gc", "t_us", "quantity", "value", "error")
    return [{k: r.get(k, "") for k in order} for r in rows]


def measured_ramp(panel):
    """Points of Fig. S7. The axis runs on beyond the reversal, so a coupling on the way back is twice the peak minus the position."""
    rows = []
    for name, n in {"S7a": 2, "S7b": 6, "S7c": 10, "S7d": 16}.items():
        points = panel[name].stroked_points((0.0, 0.0, 1.0))
        peak = points[10, 0]
        rows += [{"figure": name, "n_ions": n, "step": k, "position_khz": x, "g_khz": x if k <= 10 else max(0.0, 2 * peak - x), "sz_mean": v, "error": e} for k, (x, v, e) in enumerate(points)]
    return rows


def modes(panel):
    """The measured spectrum of six ions in Fig. S2(a), and the frequencies that the authors calculate with the fitted distances."""
    spectrum = panel["S2a"](panel["S2a"].markers((0.884, 0.769, 0.0, 0.0)))
    lines = sorted({round(p["xy"][0, 0], 3) for p in panel["S2a"].all if p["stroke"] == RED})
    return [{"kind": "spectrum", "frequency_mhz": float(f), "count": float(c)} for f, c in spectrum] + [
        {"kind": "calculated", "frequency_mhz": float(panel["S2a"]((x, 0))[0, 0]), "count": ""} for x in lines]


def published_ground_states(panel):
    """Lines of Figs. 2, S5(a) and S5(d), and the two sides of the bands of Figs. 2(a) to 2(e). `C_scaled` is the correlation times N^(1/4)."""
    rows = []

    def add(figure, n, pair, curve, axis, line):
        for g, v in line:
            c = v / n**0.25 if axis == "g_over_gc" else v  # the lines against g / g_c show the scaled correlation
            rows.append({"figure": figure, "n_ions": n, "pair": pair, "curve": curve, "g_khz": float(g) if axis == "g_khz" else "", "g_over_gc": float(g) if axis == "g_over_gc" else "",
                         "C": float(c), "C_scaled": float(c * n**0.25)})

    for d, name in enumerate(PAIRS, 1):
        add(name, 10, str(d), "nominal", "g_khz", max(panel[name].lines(BLUE), key=len))
        outline = panel[name](next(p["xy"] for p in panel[name].all if p["fill"] == GREY and np.abs(p["xy"].min(0) - panel[name].corner).max() < 0.1))
        for g in sorted({round(x, 2) for x in outline[:, 0]}):  # the band is one closed outline with the same couplings on both sides
            side = outline[abs(outline[:, 0] - g) < 2e-3, 1]
            add(name, 10, str(d), "low", "g_khz", [(g, side.min())])
            add(name, 10, str(d), "high", "g_khz", [(g, side.max())])
    for n, colour in SIZES.items():
        add("2f", n, "center", "nominal", "g_over_gc", max(panel["2f"].lines(colour), key=len))
    for name, pair in (("S5a", "half"), ("S5d", "center")):
        for colour, n in SIZES_S5.items():
            add(name, n, pair, "nominal", "g_over_gc", next(q for q in panel[name].lines(colour) if len(q) == 26))
    return rows


def published_dynamics(panel):
    """Curves of Figs. 3 and S8 every 2 microseconds."""
    rows = []
    times = np.arange(0, 401, 2.0)
    for n, weak, strong in ((2, 2, 7), (4, 1, 6)):
        for g, colour in ((weak, RED), (strong, BLUE)):
            columns = {q: panel[p].outlined_curve(colour, times) for p, q in CURVES.items() if (p in ("3a", "3b", "3c")) == (n == 2)}
            rows += [{"figure": "3a-c" if n == 2 else "3d-g", "n_ions": n, "cutoff": "", "g_khz": g, "t_us": int(t), **{q: float(v[k]) for q, v in columns.items()}} for k, t in enumerate(times)]
    times = np.arange(0, 501, 2.0)
    curves = {(q, cut): np.interp(times, *max(panel[p].lines(colour), key=len).T) for p, q in (("S8a", "sz_edge"), ("S8b", "sz_mid")) for colour, cut in CUTOFFS.items()}
    for cut in CUTOFFS.values():
        rows += [{"figure": "S8", "n_ions": 4, "cutoff": cut, "g_khz": 6, "t_us": int(t), **{q: float(curves[q, cut][k]) for q in ("sz_edge", "sz_mid")}} for k, t in enumerate(times)]
    order = ("figure", "n_ions", "cutoff", "g_khz", "t_us", "sz_edge", "sz_mid", "S_bits", "n_loc_edge", "n_loc_mid")
    return [{k: r.get(k, "") for k in order} for r in rows]


def reading_error(panel):
    """The points for 2, 6, 10 and 16 ions are drawn in Fig. 2(f) and in Fig. S6. Print the largest difference between the two readings."""
    for name, (n, colour) in SIZES_S6.items():
        a = np.unique(panel["2f"].stroked_points(SIZES[n]).round(6), axis=0)
        b = np.unique(panel[name].filled_points(colour).round(6), axis=0)
        a = a[a[:, 0] > 0.12]
        difference = np.abs(a - b).max(0)
        print(f"{n} ions, Fig. 2(f) against {name}: coupling {difference[0]:.5f}, correlation {difference[1]:.5f}, error bar {difference[2]:.5f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("source", type=Path, help="folder with Fig2.pdf, Fig3.pdf and the figures of the supplement")
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parents[2] / "data")
    args = parser.parse_args()
    drawings = {}
    for name, digest in SHA256.items():
        file = args.source / f"{name}.pdf"
        if hashlib.sha256(file.read_bytes()).hexdigest() != digest:
            raise SystemExit(f"{file.name} is not the file of version 3")
        drawings[name] = paths(file)
    panel = {name: Panel(name, drawings) for name in AXES}
    print(f"largest distance of a major tick from its expected position: {max(p.tick_error() for p in panel.values()):.4f} points")
    reading_error(panel)
    args.output.mkdir(parents=True, exist_ok=True)
    write(args.output / "measured.csv", measured(panel))
    write(args.output / "measured_ramp.csv", measured_ramp(panel))
    write(args.output / "mode_spectrum.csv", modes(panel), digits=5)
    write(args.output / "published_ground_states.csv", published_ground_states(panel))
    write(args.output / "published_dynamics.csv", published_dynamics(panel))


if __name__ == "__main__":
    main()
