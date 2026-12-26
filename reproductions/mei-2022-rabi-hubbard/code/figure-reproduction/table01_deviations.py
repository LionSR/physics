"""Tables 1 and 2 of the report: mean absolute deviation of every theory from the experiment, and the number of points within the error bars.

usage: table01_deviations.py

Reads comparison.csv and writes table01_deviations.md. Its last table adds the weak coupling and the harmonic approximation to Table 2.
"""
import numpy as np

from common import GENERATED, read

PAIRS = {"2a": "5 and 6", "2b": "4 and 6", "2c": "4 and 7", "2d": "3 and 7", "2e": "3 and 8"}
SPINS = {"3a": "2 ions, first", "3d": "4 ions, first", "3e": "4 ions, second", "3h": "16 ions, first", "3i": "16 ions, eighth"}
GROUND, EVOLUTION = ("published", "dmrg", "variational"), ("exact", "published", "variational", "harmonic")


def score(rows, theory):
    """Number of points, median error bar, mean absolute deviation and number of points within the error bars."""
    chosen = [r for r in rows if r["theory"] == theory]
    if not chosen:
        return None
    deviation, error = (np.array([r[k] for r in chosen]) for k in ("residual", "error"))
    return len(chosen), np.median(error), np.abs(deviation).mean(), int((np.abs(deviation) <= error).sum())


def cells(rows, theories):
    points, error = next(s[:2] for t in theories if (s := score(rows, t)))
    scores = [score(rows, t) for t in theories]
    return f"{points} | {error:.3f} | " + " | ".join("–" if s is None else f"diverges ({s[3]})" if s[2] > 10 else f"{s[2]:.3f} ({s[3]})" for s in scores) + " |"


def table1(rows):
    ten = [r for r in rows if r["figure"] in PAIRS]
    lines = ["| Ions | Points | Error bar | Published DMRG | DMRG, 24 phonons | Variational state |", "|---|---:|---:|---:|---:|---:|"]
    lines += [f"| {ions} | " + cells([r for r in ten if r["figure"] == f], GROUND) for f, ions in PAIRS.items()]
    return lines + ["| all | " + cells(ten, GROUND)]


def table2(rows):
    """The strong coupling, which is the only one that moves the spins far."""
    lines = ["| Ion | Points | Error bar | Exact | Published | Variational state |", "|---|---:|---:|---:|---:|---:|"]
    for f, ion in SPINS.items():
        chosen = [r for r in rows if r["figure"] == f]
        strong = max(r["g_khz"] for r in chosen)
        lines.append(f"| {ion} | " + cells([r for r in chosen if r["g_khz"] == strong], EVOLUTION[:3]))
    return lines


def every_coupling(rows):
    lines = ["| Ion | Coupling (kHz) | Points | Error bar | Exact | Published | Variational state | Harmonic |", "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for f, ion in SPINS.items():
        for g in sorted({r["g_khz"] for r in rows if r["figure"] == f}):
            lines.append(f"| {ion} | {g:g} | " + cells([r for r in rows if r["figure"] == f and r["g_khz"] == g], EVOLUTION))
    return lines


def main():
    rows = read("comparison.csv")
    text = "\n".join([*table1(rows), "", *table2(rows), "", *every_coupling(rows)]) + "\n"
    GENERATED.mkdir(exist_ok=True)
    (GENERATED / "table01_deviations.md").write_text(text, encoding="utf-8")
    print(text, end="")


if __name__ == "__main__":
    main()
