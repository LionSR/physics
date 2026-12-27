"""Extract data/published_tables.csv from the source data of Fig. 2 of the journal article (41586_2024_8270_MOESM2_ESM.xlsx).

usage: workbook.py workbook output-folder          data/README.md says where the workbook is. Needs openpyxl.

Hole correlations g(d) - 1 minus the offset: the map (Fig. 2a), its cuts with errors (Fig. 2b), the values against the doping (Fig. 2c), and the simulation of the
authors (Fig. 2d). Distances are (along the chains, across them).
"""
import csv
import sys
from hashlib import sha256
from pathlib import Path

from openpyxl import load_workbook

CHECKSUM = "bb4ca6e4162f924eee85ab36cecf50255af81ee9956c87a1ca76fbc2f1377954"
DOPING, SIMULATION_T = 0.18, 0.41          # of Figs. 2a and 2b, and of Fig. 2d, from the caption of the figure
HEAD = ["figure", "kind", "quantity", "doping", "T/tx", "dx", "dy", "value", "error", "cell"]


def rows(book):
    sheet = {s.title: s for s in book.worksheets}
    number = lambda c: isinstance(c.value, (int, float))
    a, cuts = sheet["Fig 2a"], sheet["Fig 2b"]
    values = {}
    for line in a.iter_rows(min_row=2, max_row=8):
        for dx, c in enumerate(line[1:8]):
            if number(c):
                values[dx, line[0].value] = c.value
                yield ["2a", "measured", "holes", DOPING, "", dx, line[0].value, c.value, "", c.coordinate]
    for dx, dy, value, error in cuts.iter_rows(min_row=2, max_col=4):
        if number(value):
            assert abs(values[dx.value, dy.value] - value.value) < 1e-12          # the same numbers stand in two panels
            yield ["2b", "measured", "holes", DOPING, "", dx.value, dy.value, value.value, error.value, value.coordinate]
    for name, kind, T in (("2c", "measured", ""), ("2d", "simulation", SIMULATION_T)):
        s = sheet[f"Fig {name}"]
        head = [str(c.value) for c in s[1]]
        for k, title in enumerate(head):
            if title.startswith("correlation distance") and "error" not in title:
                dx, dy = (int(d) for d in title.split("(")[1].split(")")[0].split(","))
                for line in s.iter_rows(min_row=2):
                    if number(line[0]):
                        error = line[head.index(f"{title} error")].value if f"{title} error" in head else ""
                        yield [name, kind, "holes", line[0].value, T, dx, dy, line[k].value, error, line[k].coordinate]


def main(source, target):
    if sha256(source.read_bytes()).hexdigest() != CHECKSUM:
        raise SystemExit(f"{source.name} is not the version that was used here")
    table = [[f"{x:.6g}" if isinstance(x, float) else x for x in r] for r in rows(load_workbook(source, data_only=True))]
    target.mkdir(parents=True, exist_ok=True)
    with open(target / "published_tables.csv", "w", newline="", encoding="utf-8") as f:
        csv.writer(f, lineterminator="\n").writerows([HEAD, *table])
    print("wrote", target / "published_tables.csv", len(table), "rows")


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:3]))
