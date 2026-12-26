"""Echoes of one, two or three groups of ions with a Gaussian oscillator, for the inputs printed in the paper.

The ions of a group have the same coupling and phase and form one large spin. For every set of spin projections the
oscillator is in a displaced and squeezed state, with the same squeezing for all of them (`gaussianx.tn.ClusteredDicke`).
There is no limit on the number of vibrational quanta, but the restriction to this form is an approximation.
`explicit_oscillator.py` measures its error.
"""

from functools import partial
from pathlib import Path
from time import perf_counter
from typing import Literal

import jax
import jax.numpy as jnp
import numpy as np

from explicit_oscillator import COUPLINGS, DATA, PHASES, TIMES
from gaussianx.experiment import Config, cache_or_run, run_cli, write_rows
from gaussianx.tn import ClusteredDicke

# Couplings in kHz and phases in multiples of pi, by number of groups, as printed in the paper.
GROUPS = {m: (COUPLINGS[m], PHASES[m]) for m in COUPLINGS}
# Runge-Kutta steps in 0.125 ms, bond dimension between the groups, and transverse field in kHz.
BASELINE = {1: (192, 1, 0.09), 2: (24, 31, 0.09), 3: (24, 21, 0.09)}
VARIANTS = {
    1: ((12, 12, 0.09), (24, 1, 0.09), (48, 1, 0.09), (384, 1, 0.09)),
    2: ((12, 12, 0.09), (48, 31, 0.09), (24, 31, 0.085)),
    3: ((12, 12, 0.09),),
}


class Settings(Config):
    """One run. Its values define the run id in the tables."""

    groups: int
    g: tuple[float, ...]
    phase_pi: tuple[float, ...]
    field_khz: float
    steps: int
    bond: int
    ions: int = 60
    detuning_khz: float = 0.5


class Options(Config):
    """Compute the echoes, or repeat them with other settings (`--action checks`)."""

    action: Literal["echo", "checks"] = "echo"
    groups: tuple[Literal[1, 2, 3], ...] = (1, 2, 3)
    output: Path | None = None
    """Table to write, `runs/echo.csv` or `runs/checks.csv` by default."""
    root: Path = Path("runs/grouped")
    force: bool = False
    """Repeat runs that are stored under `root`."""


@partial(jax.jit, static_argnames=("steps", "bond"))
def trajectories(model, steps, bond):
    def trajectory(phi):
        return model.echo(model.product_state(phi), TIMES[1], samples=len(TIMES), steps=steps, max_bond=bond)

    return jax.vmap(trajectory)(jnp.array([jnp.pi, -jnp.pi / 2]))


def simulate(cfg):
    """Mean spin components and total spin for both initial states at all times."""
    with jax.enable_x64():
        f = 2 * jnp.pi * jnp.array(cfg.g) * jnp.exp(-1j * jnp.pi * jnp.array(cfg.phase_pi)) / jnp.sqrt(cfg.ions)
        n = cfg.ions // cfg.groups
        model = ClusteredDicke((n,) * cfg.groups, f, -2 * jnp.pi * cfg.detuning_khz, 2 * jnp.pi * cfg.field_khz, n * f.sum())
        start = perf_counter()
        obs = trajectories(model, cfg.steps, cfg.bond)
        values = np.asarray(jnp.concatenate([obs.pauli, obs.spin_squared[..., None]], axis=-1))
        wall = perf_counter() - start
        if not np.all(np.isfinite(values)) or np.max(abs(values)) > 1 + 1e-8:
            raise ArithmeticError("Unstable integration: increase the number of steps")
        return {"seconds": wall}, {"values": values, "photons": np.asarray(obs.photons)}


def run(groups, setting, options):
    g, phases = GROUPS[groups]
    steps, bond, field = setting
    params = Settings(groups=groups, g=g, phase_pi=phases, field_khz=field, steps=steps, bond=bond)
    result = cache_or_run(params, lambda _: simulate(params), root=options.root, slug=f"echo{groups}", force=options.force)
    print(f"{groups} group(s), {steps} steps, bond {bond}, {1000 * field:g} Hz: run {result.id}, {result.metrics['seconds']:.1f} s", flush=True)
    return result


def echo(options):
    """Rows of `echo.csv`. The columns `mean_*` average over all times up to the present one."""
    for m in options.groups:
        result = run(m, BASELINE[m], options)
        for axis, values in zip("xy", result.load_arrays()["values"]):
            means = np.cumsum(values[:, :3], axis=0) / np.arange(1, 18)[:, None]
            for t, spin, mean in zip(TIMES, values, means):
                yield [axis, m, t, *spin, *mean, result.id]


def checks(options):
    """Rows of `checks.csv`: largest changes for other settings, and the distance from the published curves."""
    source = np.genfromtxt(DATA / "reference.csv", delimiter=",", names=True, dtype=None, encoding="utf8")
    for m in options.groups:
        baseline = run(m, BASELINE[m], options).load_arrays()["values"]
        for setting in VARIANTS[m]:
            other = run(m, setting, options)
            for axis, values, old in zip("xy", other.load_arrays()["values"], baseline):
                rows = source[(source["clusters"] == m) & (source["initial"] == axis)]
                published = np.column_stack([rows["theory_" + k] for k in "xyz"])
                distance = np.sqrt(np.mean((values[:, :3] - published) ** 2))
                yield [axis, m, *setting, *np.max(abs(values - old), axis=0), distance, other.id]


def main(options):
    rows, columns = {
        "echo": (echo, "initial clusters time_ms x y z s2 mean_x mean_y mean_z run"),
        "checks": (checks, "initial clusters steps bond field_khz max_dx max_dy max_dz max_ds2 rms_theory run"),
    }[options.action]
    output = options.output or Path("runs") / f"{options.action}.csv"
    write_rows(output, list(rows(options)), columns.split())
    print("wrote", output)


if __name__ == "__main__":
    run_cli(Options, main)
