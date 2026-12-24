"""Extract the light-pulse data of arXiv:2511.02125v3 from the authors' Zenodo record.

    python -I code/src/extract.py --source FOLDER --figures FOLDER

The record 10.5281/zenodo.17483197 holds four archives (CC BY 4.0). Its Python files are read as
text and never run. The script needs only NumPy, so `-I` can keep Python from importing anything
else. It checks the checksums of the archives and graphics and writes

- `angles.csv`: the circuit parameters in the authors' program for the half-filled lattice,
- `pair_map.csv`: the pair correlation of Fig. 1(g) for each displacement,
- `measured.csv`: averages over the shots, with standard errors, and the error-mitigated averages
  that the paper prints in Fig. S19 and Table S4, which the record does not contain,
- `published_exact.csv`: the exact value in Fig. S22(a),
- `published_steps.csv`: the exact values in Fig. S24, from before the pulse to one step after it.

It also checks that the programs sent to the device contain the same angles, apart from signs and
order, and that the released map agrees with the shots.
"""

import argparse
import ast
import csv
import hashlib
import io
import json
import re
import zipfile
from collections import Counter
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[2] / "data"
MD5 = {
    "generating_code.zip": "923c32312d1d060469d67537c34c4fa7",
    "guppy_circuits.zip": "f2bb9e10faa878ff92cd3a519a89e2a6",
    "csv_files.zip": "852a16e66ee698abc4210496e9a0d894",
    "shots_and_analysis.zip": "77e15a4682627facb54f9e68ca62a814",
    "eta_stag_mitigated.svg": "6cb589a9df8e7d9445f1f74ad85f93bf",
    "fermioniq_composite.svg": "7afbb7460c856ad21fb8a2947a21ae1d",
    "psd-2-1.svg": "4dd2b66efe8168ba056b125dd6fd4172",
    "psd-2-2.svg": "4b9b420c1e684e90fecec6c778c8aca9",
    "psd-2-3.svg": "fcc75d3e05d036f4ccfdd2dfd72c8213",
    "psd-2-4.svg": "1f4f88d244c5e417bc5e1a191df38d21",
    "psd-2-5.svg": "3a0ccb11bf2a55d7167619fb6d6d6771",
    "psd-2-6.svg": "a8f6da29211b934c809518f3634d4d4a",
    "psd-2-7.svg": "4a8643b178b081c19746becb323a955f",
    "psd-2-8.svg": "6491703836963df0e443e1afec343c94",
}
# Stage of the experiment, table of Fig. 1(g), prefix of the program and shot files, Trotter steps.
STAGES = {
    "before": ("1g_eta_before_pulse", "eta0-eta", 0),
    "pulse": ("1g_eta_after_pulse+0", "etadiag1-eta", 2),
    "relax1": ("1g_eta_after_pulse+1", "etadiag-extra1step-eta", 3),
    "relax2": ("1g_eta_after_pulse+2", "etadiag-extra2step-eta", 4),
    "horizontal": (None, "eta1-eta", 2),
}
# Error-mitigated doublon density of Table S4 with its standard error.
TABLE_S4 = {"before": (0.0378, 0.0032), "pulse": (0.292, 0.0081), "relax1": (0.252, 0.012), "relax2": (0.261, 0.014)}
# Panels of Fig. S24: Trotter steps, displacement (x, y), and the values at the lowest and the highest vertical tick.
FIG_S24 = {
    "a": (0, 1, 0, 0.0, 0.015),
    "b": (1, 0, 0, 0.25, 0.4),
    "c": (1, 1, 1, 0.0, 0.02),
    "d": (1, 1, 3, -0.02, 0.0),
    "e": (2, 1, 0, 0.0, 0.1),
    "f": (2, 1, 1, -0.06, 0.0),
    "g": (2, 2, 0, -0.06, 0.0),
    "h": (3, 2, 0, -0.03, 0.0),
}
L = 6
N = L * L
U = 8


def write(path, rows, columns):
    """Write a table with the columns named in one string."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(columns.split())
        out.writerows(rows)


def published(folder, name):
    data = (folder / name).read_bytes()
    if hashlib.md5(data).hexdigest() != MD5[name]:
        raise ValueError(f"{name} differs from the published file")
    return data


def archive(folder, name):
    return zipfile.ZipFile(io.BytesIO(published(folder, name)))


def graphic(folder, name):
    return published(folder, name).decode()


def angles(code):
    """Literal parameters assigned in `run_circuit`, including the steps of the longest run."""
    tree = ast.parse(code.read("single_layer_half_filled/eta.py").decode())
    found = {}
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and node.targets[0].id in ("timesprep", "times", "dt"):
            found[node.targets[0].id] = ast.literal_eval(node.value)
        if isinstance(node, ast.Assign) and node.targets[0].id == "times_pulse":
            steps = [[e.id if isinstance(e, ast.Name) else ast.literal_eval(e) for e in row.elts]
                     for row in node.value.elts]
            found["steps"] = max(found.get("steps", []), steps, key=len)
    heisenberg = dict(zip(("zz", "x1", "yy", "x2", "xx"), found["timesprep"], strict=True))
    hubbard = dict(zip(("hopping", "interaction", "spin"), found["times"], strict=True))
    rows = [("preparation", name, value) for name, value in (heisenberg | hubbard).items()]
    rows.append(("step", "tau", found["dt"]))
    for i, (tau, real, imag) in enumerate(found["steps"], 1):
        assert tau == "dt"
        rows += [(f"step {i}", "hopping_re", real), (f"step {i}", "hopping_im", imag)]
    return rows


def launched(code, prefix):
    """Two-qubit angles of a program sent to the device, in half turns and without sign."""
    name = next(n for n in code.namelist() if n.startswith(f"single_layer_half_filled/to_launch_{prefix}_guppy"))
    values = map(float, re.findall(r"zz_phase\(.*angle\((.+?)\)\)", code.read(name).decode()))
    return Counter(round(min(v % 4, -v % 4), 6) for v in values)


def expected(rows, steps, horizontal):
    """The same angles counted for the circuit of `circuit.py`.

    A bond takes one gate in each Heisenberg layer and two gates per spin in a hopping layer. The
    interaction takes one gate per site. After a hopping layer it shares the gate of a controlled
    Z, which has the angle 1/2. The preparation has an interaction after each half of the layer.
    """
    a = {(group, name): value for group, name, value in rows}
    tau, count = a["step", "tau"], Counter()

    def add(gates, turns):
        count[round(abs(turns), 6)] += gates

    add(2 * N, 2 * a["preparation", "zz"] / np.pi)
    add(2 * N, 2 * a["preparation", "yy"] / np.pi)
    add(8 * N, a["preparation", "hopping"] / np.pi)
    add(2 * N, 0.5 - a["preparation", "interaction"] / np.pi)
    add(2 * N, a["preparation", "spin"] / np.pi)
    if steps:
        add(N, U * tau / 4 / np.pi)
    for i in range(1, steps + 1):
        size = abs(a[f"step {i}", "hopping_re"] + 1j * a[f"step {i}", "hopping_im"])
        add(4 * N, size * tau / np.pi)
        add(4 * N, (1 if horizontal else size) * tau / np.pi)
        add(N, 0.5 + U * tau / (2 if i < steps else 4) / np.pi)
    return count


def shots(data, prefix):
    """Outcomes `t` in {-1, 0, 1} of the pair operator at each site, NaN where a qubit leaked."""
    names = [n for n in data.namelist() if n.startswith("single_layer_half_filled/shots/shots_Helios-1_" + prefix)]
    names = [n for n in names if n.split(prefix)[1].startswith(("_end", "-batch"))]
    records = [shot for name in sorted(names) for shot in json.loads(data.read(name))]
    bits = np.array([[shot.get(f"s_{j}", [np.nan])[0] for j in range(2 * N)] for shot in records], dtype=float)
    return bits[:, :N] - bits[:, N:]


def averages(t):
    """Mean and standard error over the shots of every observable, skipping leaked sites.

    The measured product carries the staggered sign, so `-t_n t_m` counts a positive correlation
    between nearest neighbours as positive, like the staggered average of the paper.
    """
    x, y = np.arange(N) % L, np.arange(N) // L
    contribution, distance, usable = {}, {}, {}
    for dx, dy in np.ndindex(L, L):
        if dx or dy:
            product = t * t[:, (x + dx) % L + (y + dy) % L * L]
            contribution[dx, dy] = -np.nanmean(product, axis=1)
            distance[dx, dy] = min(dx, L - dx) + min(dy, L - dy)
            usable[dx, dy] = np.isfinite(product).sum(axis=1)

    def part(select):
        return sum(value for r, value in contribution.items() if select(r))

    # The authors divide the sum over all pairs by the number of usable pairs.
    staggered = sum(value * usable[r] for r, value in contribution.items()) / sum(usable.values()) * (N - 1)
    doublons = np.nanmean(t**2, axis=1) / 2  # as many holes as doublons at half filling
    values = {
        "staggered": staggered,
        "doublons": doublons,
        "eta": doublons - staggered / 2,
        "distance1": part(lambda r: distance[r] == 1),
        "distance2": part(lambda r: distance[r] == 2),
        "beyond": part(lambda r: distance[r] > 2),
        "larger": part(lambda r: distance[r] > 1),
        "bond_x": contribution[1, 0],
        "bond_y": contribution[0, 1],
    }
    return {name: (v.mean(), v.std(ddof=1) / np.sqrt(len(v)), len(v)) for name, v in values.items()}


def figure_s19(text, color):
    """Values and error bars of one series in the vector graphic, whose vertical ticks are 0.2 apart."""
    tick = re.search(r'd="M[\d.]+ 0H[\d.]+M[\d.]+ ([\d.]+)H', text)
    bars = re.findall(rf'stroke="{color}" d="M([\d.]+) ([\d.]+)V([\d.]+)"', text)
    points = np.array(sorted(bar for bar in (tuple(map(float, b)) for b in bars) if bar[2] > bar[1]))
    return np.stack([points[:, 1], points[:, 2] - points[:, 1]], axis=1) * 0.2 / float(tick[1])


def figure_s22(text):
    """Exact correlation in Fig. S22(a), the horizontal red line on an axis with ticks from -0.015 to 0."""
    paths = re.findall(r'<path transform="([^"]+)"[^>]*stroke="(#\w+)" d="([^"]+)"', text)
    panel, ticks = next((place, found) for place, _, d in paths
                        if (found := re.match(r"M([\d.]+) ([\d.]+)H[\d.]+(?:M\1 [\d.]+H[\d.]+){2}M\1 ([\d.]+)H", d)))
    low, high = float(ticks[2]), float(ticks[3])
    (height,) = [float(line[1]) for place, color, d in paths
                 if (place, color) == (panel, "#e05226") and (line := re.fullmatch(r"M[-\d.]+ ([-\d.]+)H[-\d.]+", d))]
    return -0.015 * (high - height) / (high - low)


def figure_s24(text, low, high):
    """Exact correlation in a panel of Fig. S24, the dashed line between vertical ticks at `low` and `high`."""
    number = r"(-?\d*\.?\d+)"
    lines = re.findall(r'<path ([^>]*)d="([^"]+)"', text)
    line = next(d for style, d in lines if "stroke-dasharray" in style)
    height = float(re.match(rf"M{number}\s*{number}H", line)[2])
    # The path with the vertical ticks consists of horizontal strokes only.
    ticks = next(found for style, d in lines
                 if '"#808080"' in style and "V" not in d and (found := re.findall(rf"M{number}\s*{number}H", d)))
    heights = sorted(float(y) for _, y in ticks)
    return low + (high - low) * (height - heights[0]) / (heights[-1] - heights[0])


def main():
    parser = argparse.ArgumentParser(description="Extract the light-pulse data of arXiv:2511.02125v3.")
    parser.add_argument("--source", type=Path, required=True, help="folder with the four archives as downloaded from Zenodo")
    parser.add_argument("--figures", type=Path, required=True, help="folder with the graphics of Figs. S19, S22 and S24 from arXiv")
    parser.add_argument("--output", type=Path, default=DATA, help="folder of the tables")
    cfg = parser.parse_args()

    parameters = angles(archive(cfg.source, "generating_code.zip"))
    write(cfg.output / "angles.csv", parameters, "group name value")
    programs = archive(cfg.source, "guppy_circuits.zip")
    for stage, (_, prefix, steps) in STAGES.items():
        found = launched(programs, prefix)
        del found[0.5]  # controlled Z gates and the encoding
        if found != expected(parameters, steps, stage == "horizontal"):
            raise ValueError(f"The program for {stage} has other angles")

    tables = archive(cfg.source, "csv_files.zip")
    rows = []
    for stage, (name, *_) in STAGES.items():
        if name:
            table = np.loadtxt(io.BytesIO(tables.read(name + ".csv")), delimiter=",", skiprows=1)
            rows += [(stage, int(x), int(y), value, error) for x, y, value, error in table if x < 3 and y < 3]
    write(cfg.output / "pair_map.csv", rows, "stage x y value error")
    parts = Counter()
    for stage, x, y, value, _ in rows:
        parts[stage, abs(x) + abs(y)] -= (-1) ** (x + y) * value
    energy = next(csv.DictReader(io.StringIO(tables.read("1d_energy.csv").decode())))

    data = archive(cfg.source, "shots_and_analysis.zip")
    rows = [("before", "energy_raw", float(energy["raw"]), float(energy["standard_error_on_mean"]), ""),
            ("before", "energy_mitigated", float(energy["mitigated"]),
             float(energy["mitigated_standard_error_on_mean"]), "")]
    raw = []
    for stage, (name, prefix, _) in STAGES.items():
        values = averages(shots(data, prefix))
        if name:
            np.testing.assert_allclose([values["distance1"][0], values["distance2"][0]],
                                       [parts[stage, 1], parts[stage, 2]], atol=1e-12)
        rows += [(stage, name, *value) for name, value in values.items()]
        raw.append(values["staggered"][:2])
    mitigated = graphic(cfg.figures, "eta_stag_mitigated.svg")
    # The raw series of the same graphic checks the scale.
    np.testing.assert_allclose(figure_s19(mitigated, "#296be0"), raw[:4], atol=1e-4)
    for stage, point in zip(TABLE_S4, figure_s19(mitigated, "#e05226").round(4), strict=True):
        rows += [(stage, "staggered_mitigated", *point, ""), (stage, "doublons_mitigated", *TABLE_S4[stage], "")]
    write(cfg.output / "measured.csv", rows, "stage observable value error shots")
    exact = figure_s22(graphic(cfg.figures, "fermioniq_composite.svg"))
    write(cfg.output / "published_exact.csv", [("S22(a)", "4x4", "before", "(-1)^(x+y) P_eta(1,0)", exact)], "figure cluster stage quantity value")
    rows = [(f"S24({panel})", "4x4", steps, x, y, round(figure_s24(graphic(cfg.figures, f"psd-2-{i}.svg"), *ticks), 8))
            for i, (panel, (steps, x, y, *ticks)) in enumerate(FIG_S24.items(), 1)]
    write(cfg.output / "published_steps.csv", rows, "figure cluster step x y value")


if __name__ == "__main__":
    main()
