"""Echoes of ions with individual couplings: every ion is one site of a matrix product state (`gaussianx.tn.SiteDicke`).

The couplings are read from figures of the paper by `digitize_couplings.py`. The phases of the single ions are not
published for the crystal of 60 ions, so `--pattern` chooses between assumptions about them. Two more patterns repeat
the models with two and three groups, for which `explicit_oscillator.py` gives the exact solution. The table goes to
`runs/individual/`, and its name lists the settings.
"""

from pathlib import Path
from time import perf_counter
from typing import Literal

import jax
import jax.numpy as jnp
import numpy as np

from gaussianx.experiment import Config, cache_or_run, replace, run_cli, write_rows
from gaussianx.tn import SiteDicke
from grouped_echo import GROUPS

DATA = Path(__file__).resolve().parents[2] / "data"
RUNS = Path("runs/individual")


class Settings(Config):
    """One trace. The values define the run id in the table, together with the couplings and phases."""

    pattern: Literal["zero", "group3", "curves", "two", "three", "map200", "map200_opposite"] = "zero"
    """`zero`: 60 ions with all phases zero. `group3`: every ion has the printed mean phase of its group in the division
    into three groups. `curves`: the same with the opposite sign and a field of 85 Hz, as in the published curves.
    `two`, `three`: every ion has the printed coupling and phase of its group, as a test of the method.
    `map200`: 200 ions with the phases as drawn. `map200_opposite`: the same with the opposite sign of the phases."""
    initial: Literal["x", "y", "plus_x", "plus_y"] = "y"
    """Spins along -x, -y, +x or +y."""
    spacing: float = 0.25
    """Distance between two times in ms."""
    samples: int = 17
    """Number of times, starting at zero."""
    steps: int = 4
    """Time steps in half of the spacing."""
    bond: int = 4
    """Largest bond dimension."""
    krylov: int = 6
    """Krylov vectors of a local update."""
    force: bool = False
    """Repeat a stored run."""


class Pulse(Config):
    settings: Settings
    magnitudes: tuple[float, ...]
    phases: tuple[float, ...]


def inputs(cfg):
    large = cfg.pattern.startswith("map200")
    data = np.genfromtxt(DATA / ("map200.csv" if large else "calibration60.csv"), delimiter=",", names=True)
    if large:
        # Product of the two maps, scaled to the published mean of 0.13 kHz. The phases are taken as drawn. Their mean has
        # the opposite sign in the text, which describes this crystal with a positive detuning (supplementary/panels.md).
        g = data["light_shift_khz"] * data["com_vector"]
        g = 0.13 * g / np.mean(abs(g))
        phi = (-1 if cfg.pattern == "map200_opposite" else 1) * data["phase_from_colorbar_rad"]
    elif cfg.pattern in ("two", "three"):
        groups = {"two": 2, "three": 3}[cfg.pattern]
        g, phase_pi = (np.array(values)[data[f"group{groups}"].astype(int) - 1] for values in GROUPS[groups])
        phi = np.pi * phase_pi
    else:
        g = data["g_khz"]
        sign = {"zero": 0, "group3": 1, "curves": -1}[cfg.pattern]
        phi = sign * np.pi * data["phase_group3_pi"] + 0.0  # the sum removes negative zeros, which would change the run id
    if len(g) != (200 if large else 60) or not np.isfinite(g + phi).all():
        raise ValueError("Missing or non-finite map data")
    # `force` is cleared so that a repeated run keeps its run id.
    return Pulse(settings=replace(cfg, force=False), magnitudes=tuple(map(float, g)), phases=tuple(map(float, phi)))


def simulate(pulse):
    cfg = pulse.settings
    n = len(pulse.magnitudes)
    with jax.enable_x64():
        f = 2 * jnp.pi * jnp.array(pulse.magnitudes) * jnp.exp(-1j * jnp.array(pulse.phases)) / jnp.sqrt(n)
        # The laser is 0.5 kHz above the common vibration for 60 ions and 0.5 kHz below it for 200 ions. The paper describes
        # the second case with a positive detuning, which changes the names of the initial states (supplementary/panels.md).
        field = 0.085 if cfg.pattern == "curves" else 0.09
        model = SiteDicke(f, jnp.pi if n == 200 else -jnp.pi, 2 * jnp.pi * field, f.sum())
        phase = (0 if cfg.initial.endswith("x") else jnp.pi / 2) + (0 if cfg.initial.startswith("plus") else jnp.pi)
        state = model.product_state(phase, max_bond=cfg.bond)
        jax.block_until_ready(state)
        start = perf_counter()
        obs = jax.block_until_ready(model.echo(state, cfg.spacing, samples=cfg.samples, steps=cfg.steps, krylov_m=cfg.krylov))
        elapsed = perf_counter() - start
        if not all(np.isfinite(v).all() for v in obs) or np.max(abs(obs.site_pauli)) > 1 + 1e-8:
            raise ArithmeticError("Unphysical trace: reduce the time step")
        return {"seconds": elapsed}, {
            "xyz": np.asarray(obs.pauli),
            "sites": np.asarray(obs.site_pauli),
            "s2": np.asarray(obs.spin_squared),
            "photons": np.asarray(obs.photons),
        }


def main(cfg):
    pulse = inputs(cfg)
    run = cache_or_run(pulse, lambda _: simulate(pulse), root=RUNS, slug="individual", force=cfg.force)
    data = run.load_arrays()
    name = f"{cfg.pattern}_{cfg.initial}_b{cfg.bond}_s{cfg.steps}_k{cfg.krylov}_n{cfg.samples}_dt{cfg.spacing:g}.csv"
    rows = ([i * cfg.spacing, *data["xyz"][i], data["s2"][i], data["photons"][i], run.id] for i in range(cfg.samples))
    write_rows(RUNS / name, rows, "time_ms x y z s2 photons run".split())
    print(f"run {run.id}, {run.metrics['seconds']:.1f} s, wrote {RUNS / name}")


if __name__ == "__main__":
    run_cli(Settings, main)
