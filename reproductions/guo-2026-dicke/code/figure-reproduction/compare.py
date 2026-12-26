"""Collect the measured and calculated echoes and score every calculation with the printed inputs.

usage: compare.py     write scores.csv, individual/scores.csv, guo-fig8.csv and guo-fig1g.csv to generated/

The other scripts import the experiment, the calculated curves and the measures of deviation from here. An array of a trace has 17 rows, one for each time, and
four columns: the mean of sigma^x, sigma^y and sigma^z over all ions, and the total spin over its largest value.
"""
import csv

import numpy as np

from common import GENERATED, ROOT, read

TIMES = np.arange(17) / 4
COLUMNS = ("x", "y", "z", "s2")
MODELS = {"equal": "Equal couplings", "two": "Two groups", "three": "Three groups", "individual": "Individual couplings"}
GROUPS = {"equal": 1, "two": 2, "three": 3}
HALVES = ("x_1", "y_1", "z_1", "x_2", "y_2", "z_2")
"""Columns of the tables with the mean spin of the strongly and of the weakly coupled half."""
PRINTED = {"equal": (0.16,), "two": (0.23, 0.09), "three": (0.26, 0.14, 0.07)}
"""Mean coupling of every group in kHz, as printed in the paper."""
INDIVIDUAL = "individual/{}_{}_b4_s4_k6_n17_dt0.25.csv"
START = {"x": "-x", "y": "-y", "plus_x": "+x", "plus_y": "+y"}
"""Direction of the spins at the beginning, by its name in the tables."""
FIRST, SECOND = ("x", "y"), ("plus_x", "plus_y")
"""Initial states of the two measurements."""
MEASUREMENTS = {"first": FIRST, "second": SECOND}


def select(rows, names=COLUMNS, **values):
    """Columns of the rows with the given values, as an array."""
    return np.array([[r[n] for n in names] for r in rows if all(r[k] == v for k, v in values.items())])


def experiment(names, starts):
    """Columns of the measured tables by initial state. The first table repeats the measured values for every published curve."""
    rows = [r for r in read("reference.csv") if r["clusters"] == 1] + read("second60.csv")
    return {a: select(rows, names, initial=a) for a in starts}


def measured(starts=FIRST):
    """Traces of the experiment by initial state."""
    return experiment(COLUMNS, starts)


def errors(starts=FIRST):
    """Standard errors of the three spin components. The released files have none for the total spin."""
    return experiment(("se_x", "se_y", "se_z"), starts)


def traces(starts=FIRST):
    """All calculated traces, by model, inputs and initial state.

    `printed`: values printed in the paper, Gaussian oscillator for the groups. `exact`: the same with an explicit oscillator.
    `field` and `phases`: explicit oscillator with 85 Hz or with opposite phases. `curves`: inputs of the published
    curves. `zero`: individual couplings without phases. `published`: the curves of the paper, without the total spin.
    The Gaussian oscillator and the published curves exist only for the first measurement.
    """
    echo, explicit, source = read("echo.csv"), read("explicit.csv"), read("reference.csv")
    out = {}
    for a in starts:
        for model, m in GROUPS.items():
            if a in FIRST:
                out[model, "printed", a] = select(echo, initial=a, clusters=m)
            for inputs in ("printed", "field", "phases", "curves"):
                out[model, "exact" if inputs == "printed" else inputs, a] = select(explicit, inputs=inputs, groups=m, initial=a)
            if a in FIRST:
                curve = select(source, ("theory_x", "theory_y", "theory_z"), initial=a, clusters=m)
                out[model, "published", a] = np.column_stack([curve, np.full(len(curve), np.nan)])
        for pattern, inputs in (("group3", "printed"), ("zero", "zero"), ("curves", "curves")):
            out["individual", inputs, a] = select(read(INDIVIDUAL.format(pattern, a)))
    return out


def phase_range(calculated, a, column):
    """Lowest and highest value of one column at every time, over the three assumptions about the individual phases."""
    choices = np.array([calculated["individual", inputs, a][:, column] for inputs in ("printed", "zero", "curves")])
    return choices.min(0), choices.max(0)


def fitted(names=COLUMNS):
    """Traces of individual couplings with fitted inputs, by factor of the phases, name of the fit and initial state."""
    rows = read("fitted_curves.csv")
    keys = dict.fromkeys((r["phases"], r["fit"], r["initial"]) for r in rows)
    return {(phases, fit, a): select(rows, names, phases=phases, fit=fit, initial=a) for phases, fit, a in keys}


def angle(halves):
    """Angle in degrees between the mean spins of the strongly and the weakly coupled half, from the six columns x_1 to z_2."""
    strong, weak = halves[:, :3], halves[:, 3:]
    cosine = np.sum(strong * weak, axis=1) / (np.linalg.norm(strong, axis=1) * np.linalg.norm(weak, axis=1))
    return np.degrees(np.arccos(np.clip(cosine, -1, 1)))


def chi_square(trace, a):
    """Sum of the squared deviations in units of the error bars, over the 51 values of one initial state."""
    return np.sum(((trace[:, :3] - measured([a])[a][:, :3]) / errors([a])[a]) ** 2)


def deviation(trace, a):
    """Mean absolute deviation from the experiment for every column."""
    return np.mean(abs(trace - measured([a])[a]), axis=0)


def inside(trace, a):
    """Number of the 51 values of the mean spin that lie within the error bars."""
    return int((abs(trace - measured([a])[a])[:, :3] <= errors([a])[a]).sum())


def in_error_bars(trace, a):
    """Mean absolute deviation of the spin components in units of the median error bar."""
    return deviation(trace, a)[:3].mean() / np.median(errors([a])[a])


def rms(x):
    return np.sqrt(np.mean(x**2))


def scores(calculated):
    """Rows of `scores.csv`, for the grouped models with the printed inputs."""
    run = {r["clusters"]: r["run"] for r in read("echo.csv")}
    for model, m in GROUPS.items():
        for a, experiment in measured().items():
            trace, published = calculated[model, "printed", a], calculated[model, "published", a]
            yield {"initial": a, "clusters": m, "chi2_source": chi_square(published, a), "chi2_ngs": chi_square(trace, a),
                   "rms_theory": rms((trace - published)[:, :3]), "rms_exp": rms((trace - experiment)[:, :3]),
                   "rms_s2": rms((trace - experiment)[:, 3]), "run": run[m]}


def individual_scores(calculated):
    """Rows of `individual/scores.csv`."""
    for pattern, inputs in (("zero", "zero"), ("group3", "printed")):
        for a, experiment in measured().items():
            trace = calculated["individual", inputs, a]
            # One component after the other in memory: the order of the sums sets the last digit of the table.
            difference, error = (np.ascontiguousarray(x.T) for x in ((trace - experiment)[:, :3], errors()[a]))
            yield {"pattern": pattern, "initial": a, "chi2": np.sum((difference / error) ** 2), "rms_pauli": rms(difference),
                   "rms_s2": rms((trace - experiment)[:, 3]), "final_s2": trace[-1, 3], "run": read(INDIVIDUAL.format(pattern, a))[0]["run"]}


def points(task, calculated):
    """One row for every measured value and model with the printed inputs or without phases, with a verdict."""
    theories = {"group3": ("individual", "printed"), "zero": ("individual", "zero"), "m1": ("equal", "printed"),
                "m2": ("two", "printed"), "m3": ("three", "printed")}
    for theory, key in theories.items():
        for a, experiment in measured().items():
            for k in (3,) if task == "guo-fig1g" else (0, 1, 2):
                label = "Normalized S²" if k == 3 else "σ" + COLUMNS[k]
                for i, t in enumerate(TIMES):
                    value, prediction = experiment[i, k], calculated[*key, a][i, k]
                    error = None if k == 3 else errors()[a][i, k]
                    if k == 3:
                        finding = "inconclusive", "No error on the archived second moments"
                    elif key[0] == "individual":
                        finding = "inconclusive", "Individual phases unavailable"
                    else:
                        finding = "within" if value - error <= prediction <= value + error else "outside", ""
                    yield dict(zip("task theory id observable time_ms value err_lo err_hi prediction mc_se finding reason".split(),
                                   (task, theory, f"{a}-{COLUMNS[k]}-{i}", f"{label} from −{a}", t, value, error, error, prediction, None, *finding)))


def main():
    calculated = traces()
    tables = {"scores.csv": scores(calculated), "individual/scores.csv": individual_scores(calculated)}
    tables |= {f"{task}.csv": points(task, calculated) for task in ("guo-fig8", "guo-fig1g")}
    for name, rows in tables.items():
        rows, path = list(rows), GENERATED / name
        path.parent.mkdir(parents=True, exist_ok=True)
        with open(path, "w", newline="", encoding="utf-8") as f:  # all digits, unlike `common.write`
            out = csv.DictWriter(f, rows[0], lineterminator="\n")
            out.writeheader()
            out.writerows(rows)
        print("wrote", path.relative_to(ROOT))


if __name__ == "__main__":
    main()
