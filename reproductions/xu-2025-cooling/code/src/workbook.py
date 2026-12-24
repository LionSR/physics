"""Extract data/source.csv and data/published_simulations.csv from the source data of the journal article.

The first workbook belongs to Fig. 3 (41586_2025_9112_MOESM2_ESM.xlsx), the second to Extended Data Fig. 7
(41586_2025_9112_MOESM10_ESM.xlsx). data/README.md says where they are. Needs openpyxl and NumPy, not gaussianx.
"""
import csv
from argparse import ArgumentParser, RawDescriptionHelpFormatter
from hashlib import sha256
from pathlib import Path

import numpy as np
from openpyxl import load_workbook

CHECKSUMS = ("b0b31e29c6e58887396870852f7df38db978a6a6fc1e279428e2823d77560c6e",
             "7883ac09d9b8162d95ad015db6d9e1b6cafb47f2086b6b65b66fec34575b7f91")


def sheets(path, checksum, names):
    """The named panels of a workbook, after a check of its version."""
    if sha256(path.read_bytes()).hexdigest() != checksum:
        raise SystemExit(f"{path.name} is not the version that was used here")
    book = load_workbook(path, data_only=True)
    return [book["Panel " + name] for name in names]


def column(sheet, letter, start=3):
    return [cell.value for cell in sheet[letter][start - 1:] if cell.value is not None]


def measured(c, d, e, f):
    """The measured values of Fig. 3c to 3f, and the published curve of the moment against temperature."""
    yield dict(series="on_site", cell="J10", value=c["J10"].value)
    disk = [(i * i + j * j, c.cell(row=10 + i, column=10 + j).value) for i in range(-6, 7) for j in range(-6, 7) if i * i + j * j <= 36]
    yield dict(series="map_axial_mean", cell="J9,I10,K10,J11", value=np.mean([v for d2, v in disk if d2 == 1]))
    yield dict(series="map_staggered_moment", cell="D4:P16", value=np.mean([(-1)**d2 * v for d2, v in disk]))
    grid = {round(x * x): float(x) for x in column(d, "A")}
    assert len(grid) == 26 and all(column(d, other) == column(d, "A") for other in "EIM") and d["Q1"].value == "Experiment"
    for x, y, error in d.iter_rows(min_row=3, min_col=17, max_col=19):
        d2 = round(x.value**2)
        assert abs(np.sqrt(d2) - x.value) < 0.0005
        yield dict(series="radial", cell=y.coordinate, x=float(x.value), value=y.value, err_lo=error.value, err_hi=error.value,
                   d2=float(d2), curve_x=grid.get(d2))
    yield dict(series="peak", cell="AG33", value=e["AG33"].value)
    for i, cell in enumerate(e["BN"][1:]):
        assert abs(cell.value - e.cell(i + 2, i + 1).value) < 1e-12
        yield dict(series="cut", cell=cell.coordinate, x=float(i), value=cell.value)
    for x, y in f.iter_rows(min_row=2, max_col=2):
        yield dict(series="calibration", cell=y.coordinate, x=float(x.value), value=y.value)
    yield dict(series="moment", cell="E2", x=f["E4"].value, value=f["E2"].value, err_lo=f["E3"].value, err_hi=f["E3"].value)
    yield dict(series="temperature", cell="E4", value=f["E4"].value, err_lo=-f["E5"].value, err_hi=f["F5"].value)


def simulations(d, a, b):
    """The published simulations of the Hubbard model at half filling: Fig. 3d and Extended Data Fig. 7a and 7b."""
    def rows(panel, method, temperature, interaction, size, boundary, distances, values, errors=None):
        for x, y, error in zip(distances, values, errors or [None] * len(values), strict=True):
            yield dict(panel=panel, method=method, T=temperature, U=interaction, sites=size**2, boundary=boundary, d2=round(x * x), value=y, error=error)

    for letters, method, temperature in (("ABC", "AFQMC", 0.0), ("EFG", "DQMC", 0.1), ("IJK", "DQMC", 0.15), ("MNO", "DQMC", 0.25)):
        assert d[letters[0] + "1"].value == f"T={temperature:g} {method}"
        yield from rows("3d", method, temperature, 8.0, 12, "open", *(column(d, letter) for letter in letters))
    # Column A of panel a holds the distances for 16 x 16 sites. The values for 12 x 12 sites stand beside them, but belong to the distances of Fig. 3d.
    large, small = column(a, "A", 2), column(d, "E")
    for letter, name, size, boundary, distances in (("C", "12x12 PBC", 12, "periodic", small), ("D", "16x16 OBC", 16, "open", large), ("E", "16x16 PBC", 16, "periodic", large)):
        assert a[letter + "1"].value == name
        yield from rows("ED7a", "DQMC", 0.1, 8.0, size, boundary, distances, column(a, letter, 2))
    assert np.allclose(column(a, "B", 2), column(d, "F"), atol=1e-7, rtol=0)  # the setting of panel a is that of Fig. 3d at T/t = 0.1
    for letter, name, method, temperature in (("C", "T/t_0_U/t_9", "AFQMC", 0.0), ("E", "T/t_0.1_U/t_9", "DQMC", 0.1)):
        assert b[letter + "2"].value == name
        yield from rows("ED7b", method, temperature, 9.0, 12, "open", column(b, "A"), column(b, letter))


def write(path, rows):
    rows = list(rows)
    longest = max(rows, key=len)
    order = ("series", "cell", "value", "x", "err_lo", "err_hi", "d2", "curve_x")
    fields = [k for k in order if k in longest] if "series" in longest else list(longest)
    with open(path, "w", newline="", encoding="utf-8") as f:
        out = csv.DictWriter(f, fields, lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
    print("wrote", path, len(rows), "rows")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__, formatter_class=RawDescriptionHelpFormatter)
    for name, text in (("fig3", "workbook of Fig. 3"), ("extended7", "workbook of Extended Data Fig. 7"), ("folder", "folder for the two tables")):
        parser.add_argument(name, type=Path, help=text)
    options = parser.parse_args()
    c, d, e, f = sheets(options.fig3, CHECKSUMS[0], "cdef")
    a, b = sheets(options.extended7, CHECKSUMS[1], "ab")
    options.folder.mkdir(parents=True, exist_ok=True)
    write(options.folder / "source.csv", measured(c, d, e, f))
    write(options.folder / "published_simulations.csv", simulations(d, a, b))
