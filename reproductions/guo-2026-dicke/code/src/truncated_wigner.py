r"""Echoes of 60 ions with individual couplings by random classical trajectories, and fits of the inputs to both measurements.

usage: truncated_wigner.py check    compare with exact solutions for equal couplings and with matrix product states for individual ones
       truncated_wigner.py early    fit field and coupling strength to the first 0.75 ms, runs/early.csv
       truncated_wigner.py fit      fit the inputs to all times, runs/fits.csv
       truncated_wigner.py curves   evolution with the inputs in data/fits.csv, runs/fitted_curves.csv

This is the truncated Wigner method. Every spin starts as a classical vector whose component along the initial direction
is 1, while the two other components are +1 or -1 at random. The amplitude of the vibration starts at random with the
spread of the ground state. All of them follow the classical equations of motion, and averages over many random starts
give the mean spin and the total spin. The method is approximate, but much faster than matrix product states.

The fits minimize the squared deviations of the mean spin in units of the released errors, plus those of the total spin
in units of 0.02, a typical error in the plot of the paper.
"""
import argparse
import itertools
from functools import partial
from pathlib import Path

import jax
import jax.numpy as jnp
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import qmc

from explicit_oscillator import BLOCK, TIMES, read
from gaussianx.dynamics import rk4_step
from gaussianx.experiment import write_rows
from gaussianx.tn import SiteDicke

STEPS = 5
"""Runge-Kutta steps in `BLOCK`, which is half of the distance between two times."""
STARTS = {"x": (0, -1.0), "y": (1, -1.0), "plus_x": (0, 1.0), "plus_y": (1, 1.0)}
MEASUREMENTS = {"first": ("x", "y"), "second": ("plus_x", "plus_y")}
TOTAL_ERROR = 0.02

INPUTS = ("field_khz", "coupling_factor", "detuning_khz", "spread_factor", "field_width", "coupling_width", "detuning_width_khz")
"""Field, factor for all couplings, detuning, and factor for the differences of the couplings from their mean. The last three are
standard deviations from one repetition to the next, for the field and the couplings relative to their means."""
PRINTED = np.array([0.09, 1, 0.5, 1, 0, 0, 0])
LOWEST, HIGHEST = np.array([0.05, 0.3, 0.2, 0, 0, 0, 0]), np.array([0.2, 2, 1, 1.5, 0.5, 0.5, 0.5])
SCALE = np.array([0.01, 0.1, 0.05, 0.2, 0.1, 0.1, 0.1])
"""Limits of the fits, and typical changes of the inputs."""
FITS = {"printed": (), "constants": (0, 1, 2), "fluctuations": (0, 1, 2, 4, 5, 6), "spread": (0, 1, 2, 3), "both": (0, 1, 2, 3, 4, 5, 6)}
"""Inputs that every fit changes. The others keep the values in `PRINTED`."""


def columns(rows, names):
    return np.array([[float(r[n]) for n in names.split()] for r in rows])


def write(path, names, rows):
    write_rows(path, ([f"{v:.6g}" if isinstance(v, float) else v for v in row] for row in rows), names)
    print("wrote", path)


IONS = columns(read("calibration60.csv"), "g_khz phase_group3_pi group2")
"""Coupling of every ion in kHz, the printed mean phase of its third in units of pi, and its half: 1 for strong and 2 for weak couplings."""


def experiment(measurement):
    """Mean spin and total spin at all times for both starts, and their errors."""
    rows = [r for r in read("reference.csv") if r["clusters"] == "1"] + read("second60.csv")
    chosen = [[r for r in rows if r["initial"] == start] for start in MEASUREMENTS[measurement]]
    errors = np.array([columns(r, "se_x se_y se_z") for r in chosen])
    return np.array([columns(r, "x y z s2") for r in chosen]), np.pad(errors, ((0, 0), (0, 0), (0, 1)), constant_values=TOTAL_ERROR)


def progress(row):
    print(*[f"{v:.4g}" if isinstance(v, float) else v for v in row], flush=True)


def random_starts(count, seed):
    """Spins, amplitudes, and deviations of field, couplings and detuning in units of their widths. Two things reduce the noise:
    half of the spins and amplitudes are mirror images of the other half, and the deviations come from a Sobol sequence, which
    fills the normal distribution evenly."""
    rng = np.random.default_rng(seed)
    spins = rng.choice([-1.0, 1.0], size=(3, count // 2, len(IONS)))
    amplitudes = (rng.normal(size=count // 2) + 1j * rng.normal(size=count // 2)) / 2
    deviations = qmc.MultivariateNormalQMC(np.zeros(3), rng=rng).random(count // 2).T
    return np.concatenate([spins, -spins], 1), np.concatenate([amplitudes, -amplitudes]), np.concatenate([deviations, deviations], 1)


def push(factor, spread, phases):
    """Coupling of every ion with its phase, in rad per ms and divided by the root of the number of ions."""
    couplings, phase, _ = jnp.array(IONS).T
    couplings = factor * (couplings.mean() + spread * (couplings - couplings.mean()))
    return 2 * jnp.pi * couplings / jnp.sqrt(len(IONS)) * jnp.exp(1j * jnp.pi * phases * phase)


def evolve(inputs, phases, start, random, count=len(TIMES)):
    """Spins at the first `count` times, an array over times, components, trajectories and ions. `phases` multiplies the printed phases."""
    field, factor, detuning, spread, field_width, coupling_width, detuning_width = inputs
    spins, amplitudes, deviations = random
    field = 2 * jnp.pi * field * (1 + field_width * deviations[0])
    factor = factor * (1 + coupling_width * deviations[1])
    detuning = 2 * jnp.pi * (detuning + detuning_width * deviations[2])
    force = push(factor[:, None], spread, phases)

    def rates(state, sign):
        (x, y, z), a = state
        light = 2 * (a[:, None] * force).real
        turn = 2 * jnp.stack([-light * y, light * x - field[:, None] * z, field[:, None] * y])
        return turn, -1j * (((sign + z) * force.conj()).sum(-1) - detuning * a)

    def block(state, sign):
        """Evolve for `BLOCK`. The echo changes the sign of the push that does not depend on the spins."""
        return jax.lax.scan(lambda s, _: (rk4_step(rates, s, BLOCK / STEPS, sign), None), state, length=STEPS)[0]

    def second_half(states, done):
        """One more block after the pulse, for the times that need more than `done` of them."""
        longer = jax.vmap(lambda s: block(s, -1.0))(states)
        needed = done < jnp.arange(count)
        return jax.tree.map(lambda new, old: jnp.where(needed.reshape(-1, *[1] * (old.ndim - 1)), new, old), longer, states), None

    axis, sign = STARTS[start]
    first = jnp.array(spins).at[axis].set(sign), jnp.array(amplitudes)
    _, states = jax.lax.scan(lambda s, _: (block(s, 1.0), s), first, length=count)  # the states at the pulses of all times
    (spins, _), _ = jax.lax.scan(second_half, states, jnp.arange(count - 1))
    return spins


def averages(spins):
    """Mean spin components and total spin over its largest value."""
    largest = len(IONS) / 2 * (len(IONS) / 2 + 1)
    return jnp.column_stack([spins.mean((-1, -2)), ((spins.sum(-1) / 2) ** 2).sum(1).mean(-1) / largest])


@partial(jax.jit, static_argnames=("start", "count"))
def trace(inputs, phases, start, random, count=len(TIMES)):
    """Mean spin components and total spin over its largest value at the first `count` times."""
    return averages(evolve(inputs, phases, start, random, count))


@partial(jax.jit, static_argnames="start")
def trace_with_halves(inputs, phases, start, random):
    """The same at all times, and the mean spin components of the strongly and of the weakly coupled half."""
    spins = evolve(inputs, phases, start, random)
    return jnp.column_stack([averages(spins), *(spins[..., IONS[:, 2] == half].mean((-1, -2)) for half in (1, 2))])


@partial(jax.jit, static_argnames=("starts", "count"))
def residuals(inputs, phases, starts, random, values, errors, count=len(TIMES)):
    """Deviations from the experiment at the first `count` times in units of the errors."""
    calculated = jnp.stack([trace(inputs, phases, start, random, count) for start in starts])
    return ((calculated - values[:, :count]) / errors[:, :count]).ravel()


slopes = jax.jit(jax.jacfwd(residuals), static_argnames=("starts", "count"))


def fit(free, guesses, *case, **options):
    """Best result of least-squares fits from several guesses: all inputs, the sum of squares and the errors of the free inputs."""
    free, best = np.array(free), None
    for guess in guesses:
        def inputs(q):
            return jnp.array(guess).at[free].set(q)

        found = least_squares(lambda q: residuals(inputs(q), *case, **options), np.array(guess)[free], lambda q: slopes(inputs(q), *case, **options)[:, free],
                              bounds=(LOWEST[free], HIGHEST[free]), x_scale=SCALE[free], max_nfev=40)
        if best is None or found.cost < best[1]:
            best = np.array(inputs(found.x)), found.cost, np.sqrt(np.diag(np.linalg.pinv(found.jac.T @ found.jac)))
    return best


def check(args):
    """Largest differences from the exact solution for equal couplings, and from matrix product states for individual ones: the tables for
    the printed inputs, and new calculations for the fitted ones without fluctuations."""
    random = random_starts(args.trajectories, 1)

    def show(name, start, inputs, phases, other):
        change = abs(trace(inputs, phases, start, random) - other).max(0)
        print(f"{name}, {start}: largest change of the mean spin {change[:3].max():.3f}, of the total spin {change[3]:.3f}", flush=True)

    equal = PRINTED * [1, 0.16 / IONS[:, 0].mean(), 1, 0, 1, 1, 1]
    for start in STARTS:
        stored = columns([r for r in read("explicit.csv") if (r["inputs"], r["groups"], r["initial"]) == ("printed", "1", start)], "x y z s2")
        show("equal couplings", start, equal, 0.0, stored)
    for pattern, phases, field in (("group3", 1.0, 0.09), ("zero", 0.0, 0.09), ("curves", -1.0, 0.085)):
        for start in STARTS:
            stored = columns(read(f"individual/{pattern}_{start}_b4_s4_k6_n17_dt0.25.csv"), "x y z s2")
            show(pattern, start, PRINTED * [field / 0.09, 1, 1, 1, 1, 1, 1], phases, stored)
    for r in read("fits.csv"):
        if r["phases"] == "1" and r["fit"] in ("constants", "spread"):
            inputs = np.array([float(r[name]) for name in INPUTS])
            field, factor, detuning, spread, *_ = inputs
            force = push(factor, spread, 1.0).conj()
            model = SiteDicke(force, -2 * jnp.pi * detuning, 2 * jnp.pi * field, force.sum())
            for start in MEASUREMENTS[r["measurement"]]:
                axis, sign = STARTS[start]
                state = model.product_state(jnp.pi / 2 * axis + jnp.pi * (sign < 0), max_bond=4)
                found = model.echo(state, 2 * BLOCK, samples=len(TIMES), steps=4, krylov_m=6)
                show(f"{r['fit']} of the {r['measurement']} measurement", start, inputs, 1.0, np.column_stack([found.pauli, found.spin_squared]))


def early(args):
    """Rows of `early.csv`: field and coupling factor from the mean spin up to 0.75 ms. The name of one file of
    the second measurement contradicts the sign of its values, so we also reverse these components in all possible ways."""
    random, rows = random_starts(args.trajectories, 1), []
    reversals = ["".join(axes) for count in range(4) for axes in itertools.combinations("xyz", count)]
    for measurement, reverse in (("first", ""), *(("second", axes) for axes in reversals)):
        values, errors = experiment(measurement)
        values = values * [*(-1 if axis in reverse else 1 for axis in "xyz"), 1]
        errors[..., 3] = np.inf  # leaves the total spin out
        starts = [axis if values[k, 0, k] < 0 else f"plus_{axis}" for k, axis in enumerate("xy")]
        for detuning in (0.4, 0.5, 0.6):
            for used in ([0, 1], [0], [1]):
                case = 0.0, tuple(starts[k] for k in used), random, values[used], errors[used]
                (field, factor, *_), cost, (field_error, factor_error) = fit((0, 1), [PRINTED * [1, 1, detuning / 0.5, 1, 1, 1, 1]], *case, count=4)
                rows.append([measurement, reverse or "none", "xy" if len(used) == 2 else "xy"[used[0]], detuning, float(field), float(field_error),
                             float(factor), float(factor_error), 2 * float(cost)])
                progress(rows[-1])
    write(args.output / "early.csv", "measurement reversed axes detuning_khz field_khz field_error coupling_factor factor_error chi2".split(), rows)


def fits(args):
    """Rows of `fits.csv`: the inputs that every fit finds."""
    random, rows = random_starts(args.trajectories, 1), []
    for measurement in args.measurements:
        values, errors = experiment(measurement)
        starts = MEASUREMENTS[measurement]
        for phases in args.phases:
            results = {"printed": PRINTED}
            for name, free in FITS.items():
                if free:
                    if name == "constants":
                        guesses = [PRINTED * [1.1, 1, detuning / 0.5, 1, 1, 1, 1] for detuning in (0.4, 0.5, 0.6)]
                    else:
                        spreads = (0.5, 0.8) if 3 in free else (1.0,)
                        widths = ((0.1, 0.1, 0.1), (0.1, 0.1, 0.25)) if 4 in free else ((0.0, 0.0, 0.0),)
                        guesses = [[*results["constants"][:3], spread, *width] for spread in spreads for width in widths]
                    results[name], *_ = fit(free, guesses, phases, starts, random, values, errors)
                rows.append([measurement, phases, name, len(free), *results[name].round(6).tolist()])
                progress(rows[-1])
    write(args.output / "fits.csv", ["measurement", "phases", "fit", "fitted_inputs", *INPUTS], rows)


def curves(args):
    """Rows of `fitted_curves.csv`: the evolution for the inputs in `fits.csv`, averaged over random starts that the fits have not used."""
    fresh, rows = [random_starts(args.trajectories, seed) for seed in range(2, 12)], []
    for r in read("fits.csv"):
        inputs, phases = np.array([float(r[name]) for name in INPUTS]), float(r["phases"])
        for start in MEASUREMENTS[r["measurement"]]:
            curve = np.mean([trace_with_halves(inputs, phases, start, random) for random in fresh], 0)
            rows += [[r["measurement"], phases, r["fit"], start, float(t), *map(float, values)] for t, values in zip(TIMES, curve)]
    write(args.output / "fitted_curves.csv", "measurement phases fit initial time_ms x y z s2 x_1 y_1 z_1 x_2 y_2 z_2".split(), rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("action", choices=("check", "early", "fit", "curves"))
    parser.add_argument("--trajectories", type=int, default=512, help="twice a power of two, as the Sobol sequence needs it")
    parser.add_argument("--measurements", nargs="+", choices=MEASUREMENTS, default=list(MEASUREMENTS))
    parser.add_argument("--phases", nargs="+", type=float, default=[1.0, 0.0, -1.0], help="factors for the printed mean phases of three groups")
    parser.add_argument("--output", type=Path, default=Path("runs"))
    args = parser.parse_args()
    with jax.enable_x64():
        {"check": check, "early": early, "fit": fits, "curves": curves}[args.action](args)


if __name__ == "__main__":
    main()
