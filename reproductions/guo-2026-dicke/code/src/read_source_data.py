"""Collect the released values of Figs. 1(c, d), 1(g), 2(i, j), 8 and 9 of the paper in four tables.

usage: read_source_data.py 60ions_final output           write reference.csv and detunings.csv
       read_source_data.py --second folder output        write second60.csv
       read_source_data.py --shots raw output            write crystal200.csv

`60ions_final` is the folder of this name in `source_data_1206.rar`, version 6 of
https://doi.org/10.6084/m9.figshare.31307455 (MD5 99c98af1072163108bc62151529cdab1). Its JSON files contain the measured
means, second moments and standard errors, and the calculated curves for one, two and three groups. The program checks
that every error follows from the mean and the second moment of the same axis, and that the values give the chi-square
that the paper prints. The authors calculated the curves from +x and reversed the sign of x in their plots, which is
repeated here.

`folder` contains the two folders whose names begin with `60ions1225` and belong to Fig. 2 of the paper. They hold a second
measurement of the 60 ions, for spins that start along +x and +y.

`raw` is the content of `fig9_S2_evolution/raw.rar` in the same archive, with the single shots of 200 ions.
"""
import csv
import json
import re
import sys
from pathlib import Path

import numpy as np

TIMES = np.arange(17) / 4
CHI2 = {"x": (6.9, 3.7, 2.9), "y": (6.7, 2.5, 2.0)}
"""Printed values for one, two and three groups, in thousands."""


def write(path, columns, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(columns.split())
        out.writerows(rows)
    print("wrote", path)


def load(folder, pattern):
    (file,) = Path(folder).glob(pattern + ".json")
    data = json.loads(file.read_text())
    np.testing.assert_array_equal(data["tlist"], TIMES)
    return data["data_evol"]


def xyz(data, suffix=""):
    return np.array([data[p + suffix] for p in "xyz"]).T


def experiment(data):
    """Mean spin, total spin over its largest value, 30 * 31, and standard errors of the mean spin of 60 ions."""
    value, error, second = xyz(data), xyz(data, "_errorbar"), xyz(data, "_s2")
    # The moments belong to 2 S_p / 60 in 200 repetitions. The test would fail if two axes were interchanged.
    np.testing.assert_allclose(error, np.sqrt((second - value**2) / 200), rtol=1e-6)
    return value, second.sum(axis=1) * 60 / 62, error


def main(folder, output):
    def curve(initial, groups, detuning=0.5):
        return xyz(load(folder, f"nsub={groups} ini_{initial}" if groups < 3 else f"ini=*{initial}_*d={detuning}*")) * [-1, 1, 1]

    rows, detunings = [], []
    for initial in "xy":  # both initial states point along the negative axis
        value, total, error = experiment(load(folder, f"Exp ini_{initial}"))
        for groups in (1, 2, 3):
            theory = curve(initial, groups)
            chi2 = np.sum(((value - theory) / error) ** 2)
            np.testing.assert_allclose(chi2, 1000 * CHI2[initial][groups - 1], atol=50, rtol=0)
            print(f"from -{initial}, {groups} group(s): chi-square {chi2:.0f}")
            rows += [[initial, groups, t, *v, s, *e, *c] for t, v, s, e, c in zip(TIMES, value, total, error, theory)]
        for detuning in (0.4, 0.5, 0.6):
            detunings += [[initial, detuning, t, *c] for t, c in zip(TIMES, curve(initial, 3, detuning))]
    write(Path(output) / "reference.csv", "initial clusters time_ms x y z s2 se_x se_y se_z theory_x theory_y theory_z", rows)
    write(Path(output) / "detunings.csv", "initial detuning_khz time_ms x y z", detunings)


def second(folder, output):
    """The measurement for spins that start along +x and +y. The name of the second file says -y, but its first value is +0.998
    along y, and the caption of the figure says +y."""
    rows = []
    for initial, pattern in (("plus_x", "60ions1225*/*x"), ("plus_y", "60ions1225*/*-y")):
        value, total, error = experiment(load(folder, pattern))
        assert value[0, "xy".index(initial[-1])] > 0.98
        rows += [[initial, t, *v, s, *e] for t, v, s, e in zip(TIMES, value, total, error)]
    write(Path(output) / "second60.csv", "initial time_ms x y z s2 se_x se_y se_z", rows)


def shots(folder, output):
    """Mean spin and total spin of all 200 ions, the latter over its largest value, 100 * 101, with standard errors from 200
    repetitions. The files contain outcomes n of 0 and 1. The authors' programs for Figs. 1 and 2 count 1 as spin up, so the table
    contains averages of 2n - 1. Both initial states then point along the negative axis (supplementary/panels.md)."""
    def standard_error(*parts):
        """Of a sum of independently measured means over 200 repetitions."""
        return np.sqrt(sum(p.var(axis=1, ddof=1) / 200 for p in parts))

    rows = []
    for initial, name in (("x", "-x"), ("y", "y")):  # the paper calls these states +x and +y
        means, parts = [], []
        for axis in "xyz":
            (file,) = [f for f in Path(folder).glob("*/original_data.npy") if re.search(rf"axis={name},{axis} ", f.parent.name)]
            outcomes = np.load(file, allow_pickle=False)  # 0 or 1 for every time, repetition and ion
            assert outcomes.shape == (13, 200, 200)
            spins = (2 * outcomes - 1).sum(axis=2)
            means.append(spins / 200)
            parts.append(spins**2 / 4 / (100 * 101))
        columns = [*(m.mean(axis=1) for m in means), sum(p.mean(axis=1) for p in parts)]
        columns += [*(standard_error(m) for m in means), standard_error(*parts)]
        rows += [[initial, 0.375 * k, *values] for k, values in enumerate(zip(*columns))]
    write(Path(output) / "crystal200.csv", "initial time_ms x y z s2 se_x se_y se_z se_s2", rows)


if __name__ == "__main__":
    if sys.argv[1:] in (["-h"], ["--help"]):
        print(__doc__)
    elif len(sys.argv) == 4 and sys.argv[1] in ("--second", "--shots"):
        {"--second": second, "--shots": shots}[sys.argv[1]](*sys.argv[2:])
    elif len(sys.argv) == 3 and not sys.argv[1].startswith("-"):
        main(*sys.argv[1:])
    else:
        sys.exit(__doc__)
