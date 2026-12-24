"""Reading and writing the CSV tables."""

import csv
from functools import cache
from pathlib import Path

import numpy as np

from .lattice import value_names
from .paths import DATA


def convert(text):
    if text == "":
        return None
    for kind in (int, float):
        try:
            return kind(text)
        except ValueError:
            pass
    return text


def read(name, **conditions):
    """Rows of a table in `data/` as dictionaries. Keywords select rows by the value of a column.

    The flux is a string, "0" or "pi", and the time is a float.
    """
    path = DATA / name if "/" not in str(name) else Path(name)
    rows = all_rows(path, path.stat().st_mtime_ns)
    return [dict(r) for r in rows if all(r[k] == v for k, v in conditions.items())]


@cache
def all_rows(path, changed):
    """The whole table. `changed` is the time of the last change, so a file that was written again is read again."""
    with open(path, newline="") as file:
        kinds = {"flux": str, "time": float}
        return [{k: kinds.get(k, convert)(v) for k, v in row.items()} for row in csv.DictReader(file)]


def write(path, rows, digits=6):
    """Write dictionaries with equal keys. Floats are rounded to `digits` decimals."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as file:
        table = csv.DictWriter(file, list(rows[0]), lineterminator="\n")
        table.writeheader()
        for row in rows:
            table.writerow({k: number(v, digits) for k, v in row.items()})


def number(value, digits):
    if isinstance(value, (float, np.floating)):
        return f"{value:.{digits}f}".rstrip("0").rstrip(".") if np.isfinite(value) else ""
    return value


def lines(name, column="value", **conditions):
    """Lines of a table as {(size, flux, U, time): array over distances}."""
    found = {}
    for row in read(name, **conditions):
        key = row["size"], row["flux"], row["U"], row["time"]
        found.setdefault(key, {})[row["distance"]] = row[column]
    return {key: np.array([v[M] for M in sorted(v)], float) for key, v in found.items()}


def line_rows(size, flux, U, time, series, value, **columns):
    """Rows of one line. Further columns are arrays over the distances or single values."""
    rows = []
    for k, M in enumerate(range(3, 2 * size - 1)):
        extra = {name: (v[k] if np.ndim(v) else v) for name, v in columns.items()}
        rows.append(dict(size=size, flux=flux, U=U, time=time, distance=M, series=series, value=value[k]) | extra)
    return rows


def local_values(name, size, **conditions):
    """Expectation values <Z>, <ZZ> as {(flux, U, time): array} in the order of `lattice.value_names`."""
    names = value_names(size)
    return {(r["flux"], r["U"], r["time"]): np.array([r[n] for n in names], float) for r in read(name, **conditions)}
