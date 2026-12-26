r"""Echoes of one, two or three groups of ions with an explicit oscillator.

usage: explicit_oscillator.py [--inputs printed ...] [--groups 1 2 3] [--starts x y plus_x plus_y]
                                               compute the echoes
       explicit_oscillator.py --fit 2          find the inputs of the published curves
       explicit_oscillator.py --rounding 2     change every printed input by half of its last digit

All ions of a group have the same coupling, so their spins add up to one large spin. The state is an array over the
projections of these spins and the number of vibrational quanta, and nothing is assumed about its form. The results
test the Gaussian oscillator states of `grouped_echo.py` and explain the published curves. The program needs only
NumPy, for the fit also SciPy, and does not use gaussianx.

A step in time alternates between the transverse field, which rotates the spins, and the rest of the Hamiltonian. For
fixed projections the rest is a constant force on the oscillator, which has an exact solution. A composition of
fourth order combines the two parts.
"""
import argparse
import csv
import time
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[2] / "data"
IONS, DETUNING = 60, 0.5
"""Number of ions, and detuning of the laser above the common vibration in kHz."""
TIMES = np.arange(17) / 4
"""Evolution times in ms. The echo pulse is at half of each time."""
BLOCK = 0.125
"""Half of the distance between two times."""
STARTS = {"x": "-x", "y": "-y", "plus_x": "+x", "plus_y": "+y"}
"""Initial states of the first and of the second measurement by their names in the tables."""
COUPLINGS = {1: (0.16,), 2: (0.23, 0.09), 3: (0.26, 0.14, 0.07)}
PHASES = {1: (0.0,), 2: (0.056, -0.056), 3: (0.061, 0.024, -0.085)}
"""Couplings in kHz and phases in units of pi, as printed in the paper."""
INPUTS = ("printed", "field", "phases", "curves")
"""Printed values with a field of 90 Hz, the same with 85 Hz, the same with opposite phases, and the values behind the published curves."""
S = 1 / (4 - 4 ** (1 / 3))
STAGES = (S, S, 1 - 4 * S, S, S)
"""Suzuki's composition of five second-order steps to one of fourth order."""


def read(name):
    with open(DATA / name, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def parameters(inputs, groups):
    """Couplings in kHz, phases in units of pi and transverse field in kHz."""
    if inputs == "curves":  # from `--fit`, and for three groups from the names of the released files with the opposite phases
        row = next(r for r in read("published_inputs.csv") if int(r["groups"]) == groups)
        couplings, phases = ([float(row[name.format(k + 1)]) for k in range(groups)] for name in ("g_{}_khz", "phase_{}_pi"))
        return couplings, phases, float(row["field_khz"])
    sign = -1 if inputs == "phases" else 1
    return COUPLINGS[groups], sign * np.array(PHASES[groups]), 0.085 if inputs == "field" else 0.09


def times_real(state, matrix):
    """Product of a complex state and a real matrix."""
    return state.real @ matrix + 1j * (state.imag @ matrix)


class Echo:
    """Equal groups of ions, each a spin of length `size` / 2, and one oscillator with a finite number of levels."""

    def __init__(self, couplings, phases, field, levels, steps, detuning=DETUNING):
        self.groups, self.levels, self.detuning = len(couplings), levels, detuning
        self.size = IONS // self.groups
        m = self.size / 2 - np.arange(self.size + 1)
        self.lower = np.diag(np.sqrt((self.size / 2 + m[:-1]) * (self.size / 2 - m[:-1] + 1)), -1)  # S^- in the order of falling m
        self.z = 2 * np.stack([k.ravel() for k in np.meshgrid(*[m] * self.groups, indexing="ij")])  # sum of sigma^z of every group
        ladder = np.diag(np.sqrt(np.arange(1, levels)), 1)
        self.position, self.modes = np.linalg.eigh(ladder + ladder.T)

        force = 2 * np.pi * np.array(couplings) * np.exp(-1j * np.pi * np.array(phases)) / np.sqrt(IONS)
        step = BLOCK / steps
        sequence = STAGES * steps
        self.pushes = {sign: [self.push(force @ (self.z + sign * self.size), s * step) for s in STAGES] * steps for sign in (1, -1)}
        waits = np.convolve(sequence, (0.5, 0.5))  # neighbouring rotations are joined
        energy, vectors = np.linalg.eigh((self.lower + self.lower.T) / 2)
        self.turns = [(vectors * np.exp(-4j * np.pi * field * step * w * energy)) @ vectors.T for w in waits]

    def push(self, force, t):
        """Factors of the exact evolution with a constant force: rotate, displace along the position, rotate back."""
        n, w = np.arange(self.levels), -2 * np.pi * self.detuning
        shift = -force * (np.exp(1j * w * t) - 1) / w
        turn = np.exp(1j * np.outer(np.angle(shift) + np.pi / 2, n))
        phase = abs(force) ** 2 * (w * t - np.sin(w * t)) / w**2
        return turn.conj(), np.exp(-1j * np.outer(abs(shift), self.position)), turn * np.exp(1j * (phase[:, None] - w * t * n))

    def rotate(self, state, matrices):
        """Apply one matrix to the spin of every group."""
        for j, matrix in enumerate(matrices):
            state = (matrix @ state.reshape((self.size + 1) ** j, self.size + 1, -1)).reshape(-1, self.levels)
        return state

    def block(self, state, sign):
        """Evolve for `BLOCK`. The echo changes the sign of the force that does not depend on the spins."""
        state = self.rotate(state, self.turns[:1] * self.groups)
        for (before, kick, after), turn in zip(self.pushes[sign], self.turns[1:]):
            state = times_real(times_real(state * before, self.modes) * kick, self.modes.T) * after
            state = self.rotate(state, [turn] * self.groups)
        return state

    def start(self, initial):
        """All spins along the direction `STARTS[initial]`, and no vibration."""
        sign, axis = STARTS[initial]
        spin = (self.lower + self.lower.T) / 2 if axis == "x" else (self.lower.T - self.lower) / 2j
        one, spins = np.linalg.eigh(spin)[1][:, 0 if sign == "-" else -1], np.ones(1)
        for _ in range(self.groups):
            spins = np.kron(spins, one)
        return np.outer(spins, np.eye(self.levels)[0])

    def measure(self, state):
        """Mean spin components, total spin over its maximum, vibrational quanta, and the spin components of every group."""
        population = abs(state) ** 2
        z = self.z @ population.sum(1) / self.size
        unit = np.eye(self.size + 1)
        lowered = [self.rotate(state, [self.lower if k == j else unit for k in range(self.groups)]) for j in range(self.groups)]
        minus = 2 * np.array([np.vdot(state, s) for s in lowered]) / self.size
        total = self.z.sum(0) / 2
        square = np.linalg.norm(sum(lowered)) ** 2 + population.sum(1) @ (total**2 - total)
        self.top = max(self.top, population[:, -5:].sum())
        parts = np.column_stack([minus.real, -minus.imag, z])
        return [*parts.mean(0), square / (IONS / 2 * (IONS / 2 + 1)), population.sum(0) @ np.arange(self.levels), *parts.ravel()]

    def trace(self, initial):
        """Echoes at all times. They share the first halves."""
        first, out, self.top = self.start(initial), [], 0.0
        for k in range(len(TIMES)):
            state = first = self.block(first, 1) if k else first
            for _ in range(k):
                state = self.block(state, -1)
            out.append(self.measure(state))
        return np.array(out)


def fit(groups, levels, steps):
    """Fit couplings, field and phase to the published curves. The start is the printed values without phases."""
    from scipy.optimize import least_squares

    rows = [r for r in read("reference.csv") if int(r["clusters"]) == groups]  # first -x, then -y
    published = np.array([[float(r[f"theory_{p}"]) for p in "xyz"] for r in rows])

    def difference(values):
        phases = np.outer((1, -1), values[groups + 1:]).ravel() if groups == 2 else (0.0,)
        echo = Echo(values[:groups], phases, values[groups], levels, steps)
        out = np.concatenate([echo.trace(initial)[:, :3] for initial in "xy"]) - published
        print("couplings, field in kHz, phase of the first group in units of pi:", np.round(values, 5),
              f"root mean square difference {np.sqrt(np.mean(out**2)):.1e}, largest {abs(out).max():.1e}", flush=True)
        return out.ravel()

    start = [*COUPLINGS[groups], 0.09] + [0.0] * (groups == 2)
    least_squares(difference, start, x_scale=([0.01] * (groups + 1) + [0.05])[: len(start)], diff_step=2e-3, max_nfev=12)


def rounding(groups, levels, steps, output):
    """Largest changes of the mean spin and of the total spin if one printed input changes by half of its last digit."""
    couplings, phases, field = parameters("printed", groups)
    inputs = {"detuning_khz": DETUNING, "field_khz": field, **{f"g_{k + 1}_khz": g for k, g in enumerate(couplings)}}
    half = {"detuning_khz": 0.05}  # printed with one digit, the others with two

    def traces(values):
        detuning, field, *couplings = values.values()
        echo = Echo(couplings, phases, field, levels, steps, detuning)
        return {initial: echo.trace(initial)[:, :4] for initial in STARTS}

    printed, rows = traces(inputs), []
    for name, value in inputs.items():
        for sign in (-1, 1):
            changed = value + sign * half.get(name, 0.005)
            for initial, trace in traces(inputs | {name: changed}).items():
                spin, total = (abs(trace - printed[initial])[:, columns].max() for columns in (slice(3), 3))
                rows.append([groups, name, f"{changed:.3f}", initial, f"{spin:.4f}", f"{total:.4f}"])
                print(*rows[-1], flush=True)
    write(output, ["groups", "input", "value", "initial", "largest_change_spin", "largest_change_s2"], rows)


def write(path, columns, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(columns)
        out.writerows(rows)
    print("wrote", path)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--inputs", nargs="+", choices=INPUTS, default=INPUTS)
    parser.add_argument("--groups", nargs="+", type=int, choices=(1, 2, 3), default=(1, 2, 3))
    parser.add_argument("--starts", nargs="+", choices=STARTS, default=list(STARTS), help="x and y are -x and -y")
    parser.add_argument("--levels", type=int, default=256, help="levels of the oscillator")
    parser.add_argument("--steps", type=int, default=1, help="steps in 0.125 ms")
    parser.add_argument("--output", type=Path, help="table to write, by default runs/explicit.csv or runs/rounding.csv")
    parser.add_argument("--fit", type=int, choices=(1, 2), help="fit the inputs of the published curves for this number of groups")
    parser.add_argument("--rounding", type=int, choices=(1, 2, 3), help="change every printed input by half of its last digit, for this number of groups")
    args = parser.parse_args()
    if args.fit:
        return fit(args.fit, args.levels, args.steps)
    if args.rounding:
        return rounding(args.rounding, args.levels, args.steps, args.output or Path("runs/rounding.csv"))
    names = ["x", "y", "z", "s2", "photons", *(f"{p}_{group}" for group in (1, 2, 3) for p in "xyz")]
    stored = {}
    if (DATA / "explicit.csv").exists():
        stored = {(r["inputs"], int(r["groups"]), r["initial"], float(r["time_ms"])): r for r in read("explicit.csv")}
    columns = ["inputs", "groups", "initial", "time_ms", *names]
    rows = []
    for inputs in args.inputs:
        for groups in args.groups:
            begin = time.perf_counter()
            echo = Echo(*parameters(inputs, groups), args.levels, args.steps)
            for initial in args.starts:
                new = [dict(zip(columns, [inputs, groups, initial, t, *values])) for t, values in zip(TIMES, echo.trace(initial))]
                change = [abs(r[k] - float(old[k])) for r in new if (old := stored.get(tuple(r.values())[:4])) for k in names[:4]]
                print(f"{inputs}, {groups} group(s), from {STARTS[initial]}: population of the last five levels {echo.top:.0e}, "
                      + (f"largest change against data/explicit.csv {max(change):.1e}, " if change else "")
                      + f"{time.perf_counter() - begin:.0f} s", flush=True)
                rows += new
    def text(value):
        return f"{value:.10g}" if isinstance(value, float) else value

    write(args.output or Path("runs/explicit.csv"), columns, ([text(r.get(k)) for k in columns] for r in rows))  # rows of fewer groups have empty fields


if __name__ == "__main__":
    main()
