"""Extract data/measured.csv, warm.csv, published_simulations.csv and half_filling.csv from the source data of the journal article.

The four workbooks belong to Fig. 3 (41586_2025_9112_MOESM2_ESM.xlsx), Fig. 4 (41586_2025_9112_MOESM3_ESM.xlsx), Extended Data Fig. 3
(41586_2025_9112_MOESM6_ESM.xlsx) and Extended Data Fig. 5 (41586_2025_9112_MOESM8_ESM.xlsx). data/README.md says where they are.
Needs openpyxl.
"""
import csv
from argparse import ArgumentParser, RawDescriptionHelpFormatter
from hashlib import sha256
from pathlib import Path

from openpyxl import load_workbook
from openpyxl.utils import column_index_from_string, get_column_letter

CHECKSUMS = {"fig3": "b0b31e29c6e58887396870852f7df38db978a6a6fc1e279428e2823d77560c6e",
             "fig4": "471bfae328d1b562bbab8a30e24e9949a4bdb2c64ae5e63acfadfd14a23cba9c",
             "extended3": "b60954b3ed3f9e26a05382ac2325f676ff4c4f30ee27f662861cdc648bf94c52",
             "extended5": "0b7487cfceefe96cc74797985d80137de32ad4c6a135b746e1afef984a10b58d"}
DISTANCES = (1, 2, 4, 5)   # squared distances of the four correlations that are plotted against the doping
DATASETS = {"DS8": 214, "DS7": 366, "DS6": 236, "DS5": 140, "DS4": 197, "DS3": 201}   # snapshots, from Extended Data Table 1; highest doping first


def book(path, checksum):
    """The workbook, after a check of its version."""
    if sha256(path.read_bytes()).hexdigest() != checksum:
        raise SystemExit(f"{path.name} is not the version that was used here")
    return load_workbook(path, data_only=True)


def block(sheet, first, row, width):
    """The rows of numbers below a line of headings, from column `first`, until the first empty cell."""
    start = column_index_from_string(first)
    for cells in sheet.iter_rows(min_row=row + 1, min_col=start, max_col=start + width - 1):
        if not isinstance(cells[0].value, (int, float)):
            return
        yield cells


def radial(sheet, first, last):
    """Averages over all pairs with the same distance: headings with the doping, one row per distance, values and errors in turns."""
    start = column_index_from_string(first)
    head = [c.value for c in sheet[1][start - 1:start + 12]]
    assert head[0] == "bond_distance" and len(head) == 13
    for cells in block(sheet, first, 1, 13):
        d2 = round(cells[0].value**2)
        assert abs(d2**0.5 - cells[0].value) < 0.0006
        for k, name in enumerate(DATASETS):
            value, error = cells[1 + 2 * k], cells[2 + 2 * k]
            yield dict(dataset=name, heading=float(head[1 + 2 * k]), d2=d2, value=(-1)**d2 * value.value, error=error.value,
                       cell=f"{sheet.title[-1]}!{value.coordinate}")
    assert get_column_letter(start + 12) == last


def measured(fig4, extended3):
    """The correlations of the six doped clouds, averaged over regions with radius 3, 4 and 5."""
    points = dict(zip(DATASETS, block(fig4["Panel f"], "A", 2, 10), strict=True))
    singlons = extended3["Panel f"]
    regions = ((3, fig4["Panel e"], "A", "M", 2), (4, extended3["Panel a"], "I", "U", 11), (5, extended3["Panel b"], "I", "U", 20))
    for radius, sheet, first, last, row in regions:
        assert singlons.cell(row - 1, 1).value == f"Experiment r={radius}"
        density = dict(zip(DATASETS, block(singlons, "A", row, 10), strict=True))
        for r in sorted(radial(sheet, first, last), key=lambda r: (r["dataset"], r["d2"])):
            name, d2 = r["dataset"], r["d2"]
            if d2 in DISTANCES:   # the same numbers stand in two panels
                k = 2 + 2 * DISTANCES.index(d2)
                assert abs(density[name][k].value - r["value"]) < 1e-12 and abs(density[name][k + 1].value - r["error"]) < 1e-12
                if radius == 3:
                    assert abs(points[name][k].value - r["value"]) < 1e-12 and abs(points[name][k + 1].value - r["error"]) < 1e-12
            doping, error = (points[name][0].value, points[name][1].value) if radius == 3 else (r["heading"], None)
            yield dict(dataset=name, shots=DATASETS[name], region=radius, singlon=density[name][0].value, singlon_err=density[name][1].value,
                       doping=doping, doping_err=error, d2=d2, value=r["value"], error=r["error"], cell=r["cell"])


def warm(extended5):
    """The measurements at two higher temperatures, in rings of a trapped cloud."""
    for sheet, temperature in (("Panel a", 0.264), ("Panel b", 0.332)):
        for cells in block(extended5[sheet], "A", 2, 10):
            for k, d2 in enumerate(DISTANCES):
                if (value := cells[2 + 2 * k]).value is not None:
                    error = cells[3 + 2 * k].value if 3 + 2 * k < 10 else None
                    yield dict(T=temperature, U=8.2, density=cells[0].value, density_err=cells[1].value, d2=d2, value=value.value,
                               error=error if isinstance(error, (int, float)) else None, cell=f"{sheet[-1]}!{value.coordinate}")


def simulations(fig4, extended5):
    """The published simulations at U = 8 with periodic boundaries: constrained path (approximate) and determinant Monte Carlo (exact)."""
    f, a, b = fig4["Panel f"], extended5["Panel a"], extended5["Panel b"]

    def rows(cells, panel, method, temperature, sites, first, density_err=None, singlon=None):
        density = 1 - cells[0].value if panel == "4f" else cells[0].value
        for k, d2 in enumerate(DISTANCES):
            yield dict(panel=panel, method=method, T=temperature, sites=sites, density=density, density_err=density_err, singlon=singlon,
                       d2=d2, value=cells[first + 2 * k].value, error=cells[first + 1 + 2 * k].value)

    for first, temperature in (("L", 0.0), ("W", 0.1), ("AH", 0.15)):
        assert f[first + "1"].value == f"CP-AFQMC T={temperature:g}"
        for cells in block(f, first, 2, 10):
            yield from rows(cells, "4f", "CP-AFQMC", temperature, 144, 2, singlon=cells[1].value)
    assert a["A15"].value == b["A15"].value == "DQMC density" and a["A27"].value == b["A29"].value == "CP-AFQMC density"
    for cells in block(a, "A", 15, 10):
        yield from rows(cells, "ED5a", "DQMC", 0.25, 64, 2, density_err=cells[1].value)
    # Panel 4f has the same values for T = 0.25, except at half filling, where they are noisier and disagree with the exact simulation.
    for cells, other in zip(block(a, "A", 27, 9), block(f, "AS", 2, 10), strict=True):
        assert cells[0].value > 0.99 or all(abs(x.value - y.value) < 1e-12 for x, y in zip(cells[1:], other[2:], strict=True))
        yield from rows(cells, "ED5a", "CP-AFQMC", 0.25, 144, 1)
    for row, method in ((15, "DQMC"), (29, "CP-AFQMC")):
        for cells in block(b, "A", row, 9):
            yield from rows(cells, "ED5b", method, 0.33, 144, 1)


def half_filling(fig3):
    """The exact simulation of the ground state with one atom per site, on 12 x 12 sites with an edge, up to three sites apart."""
    sheet = fig3["Panel d"]
    assert sheet["A1"].value == "T=0 AFQMC"
    for distance, value, error in block(sheet, "A", 2, 3):
        d2 = round(distance.value**2)
        if d2 <= 9:
            yield dict(d2=d2, value=(-1)**d2 * value.value, error=error.value, cell=f"d!{value.coordinate}")


def write(path, rows):
    rows = list(rows)
    with open(path, "w", newline="", encoding="utf-8") as f:
        out = csv.DictWriter(f, rows[0], lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
    print("wrote", path, len(rows), "rows")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__, formatter_class=RawDescriptionHelpFormatter)
    for name, text in (("fig3", "workbook of Fig. 3"), ("fig4", "workbook of Fig. 4"), ("extended3", "workbook of Extended Data Fig. 3"),
                       ("extended5", "workbook of Extended Data Fig. 5"), ("folder", "folder for the four tables")):
        parser.add_argument(name, type=Path, help=text)
    options = parser.parse_args()
    fig3, fig4, extended3, extended5 = (book(getattr(options, name), checksum) for name, checksum in CHECKSUMS.items())
    options.folder.mkdir(parents=True, exist_ok=True)
    write(options.folder / "measured.csv", measured(fig4, extended3))
    write(options.folder / "warm.csv", warm(extended5))
    write(options.folder / "published_simulations.csv", simulations(fig4, extended5))
    write(options.folder / "half_filling.csv", half_filling(fig3))
