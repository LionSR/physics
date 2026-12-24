"""Run the light-pulse circuits of arXiv:2511.02125v3 exactly on two 16-site clusters.

Each point of the scan is one cluster, one choice of periodic or antiperiodic boundaries and one
number of up electrons. It prepares the released state and evolves that part of it through every
circuit of `circuits()`. The tables add the parts and average over the four boundary conditions,
as the experiment does.

    python code/src/run.py --shard 0 72   # the first of 72 independent jobs
    python code/src/run.py --table        # collect the finished points

With `--table` the program writes `circuits.csv`, `displacements.csv` and `prepared.csv`.
"""

from itertools import product
from pathlib import Path

import jax
import jax.numpy as jnp
import numpy as np
from scipy.linalg import expm

import circuit

from gaussianx import fock
from gaussianx.experiment import Config, run_cli, sweep, write_rows
from gaussianx.vqs.exact_sector import ExactKet

CLUSTERS = {"4x4": ((4, 0), (0, 4)), "tilted": ((4, 2), (0, 4))}
SPLITS = (2, 3, 4, 6, 12, 24)
MEASURED = (0.0, 0.75, 1.125, 1.5)  # times of the experiment
SHOWN = ("light-2", "dark-2", "light-12", "horizontal-2", "horizontal-12")  # circuits in `displacements.csv`


class Point(Config):
    periods: tuple[tuple[int, int], tuple[int, int]]
    twist: tuple[int, int]
    n_up: int


class Run(Config):
    """Evolve the points of one shard. `table` then writes the tables to `output`, which needs all points below `root`."""

    shard: tuple[int, int] = (0, 1)
    table: bool = False
    root: Path = Path("runs/light-pulse")
    output: Path = circuit.DATA


def light(steps):
    r"""Averages of $e^{iA(s)}$ over equal parts of the pulse, with $A(s)=\pi(1-\cos\omega s)/2$."""
    nodes, weights = np.polynomial.legendre.leggauss(24)
    s = (np.arange(steps)[:, None] + (nodes + 1) / 2) * circuit.PULSE / steps
    return np.exp(0.5j * np.pi * (1 - np.cos(circuit.OMEGA * s))) @ weights / 2


def circuits():
    """Step length and hopping along `x` and `y` in every Trotter step, by circuit name.

    A name ends in the number of steps of the pulse. The same number of steps follows, except after
    the horizontal pulse, which the experiment measured only at its end.
    """
    angles = circuit.released_angles()
    released = np.array([angles[f"step {i}", "hopping_re"] + 1j * angles[f"step {i}", "hopping_im"] for i in range(1, 5)])
    result = {}
    for m in SPLITS:
        pulse, after = (released[:2], released[2:]) if m == 2 else (light(m), np.ones(m))
        diagonal = np.concatenate([pulse, after])
        result[f"light-{m}"] = np.stack([diagonal, diagonal], axis=1)
        result[f"dark-{m}"] = np.ones((2 * m, 2), dtype=complex)
        if m in (2, 12):  # the hopping keeps the phase A = pi that the pulse ends with
            result[f"flipped-{m}"] = np.repeat(np.concatenate([pulse, -after])[:, None], 2, axis=1)
        if m in (2, 12, 24):
            result[f"horizontal-{m}"] = np.stack([pulse, np.ones(m)], axis=1)
    return {name: (circuit.PULSE / int(name.split("-")[1]), alpha) for name, alpha in result.items()}


def pair_map(psi, space, lattice):
    r"""Contribution of one sector to $P_\eta(r)=\sum_i\langle\Delta_i^\dagger\Delta_{i+r}+h.c.\rangle/N$."""
    weight = float(jnp.sum(psi.real**2 + psi.imag**2))
    pairs = weight * np.asarray(ExactKet(psi, space.as_spin_sector()).pair_correlations())
    sites = np.arange(lattice.n_sites)
    return np.array([2 * pairs[sites, lattice.translate(r)].real.mean() for r in lattice.cells])


def kinetic(psi, space, lattice, twist, angle=1e-4):
    r"""Contribution of one sector to $-\langle\sum(c^\dagger c+h.c.)\rangle$, from the phase of a short hop."""
    hops = (fock.apply_orbital_lift(psi, expm(1j * angle * h), space)
            for h in circuit.hopping(lattice, twist, (1.0, 1.0)))
    return -sum(float(jnp.vdot(psi, moved).imag) for moved in hops) / angle


def trace(lattice, twist, n_up, programs):
    """Contribution of the part with `n_up` up electrons to the pair map after every step.

    The norm and the energy per site, less `U / 4`, refer to the prepared state.
    """
    n, space = lattice.n_sites, circuit.sector(lattice.n_sites, n_up)
    start = circuit.prepare(lattice, twist)[n_up]
    first = pair_map(start, space, lattice)
    norm = float(jnp.sum(start.real**2 + start.imag**2))
    energy = kinetic(start, space, lattice, twist) / n + circuit.U * (first[0] / 2 - norm / 4)
    maps = {}
    for name, (tau, alphas) in programs.items():
        psi, maps[name] = start, [first]
        for alpha in alphas:
            psi = circuit.step(psi, space, circuit.hopping(lattice, twist, alpha), tau)
            maps[name].append(pair_map(psi, space, lattice))
    return {"norm": norm, "energy": energy}, {name: np.array(m) for name, m in maps.items()}


def compute(cfg, run):
    with jax.enable_x64():
        return trace(circuit.cluster(cfg.periods), cfg.twist, cfg.n_up, circuits())


def copies(n, n_up):
    """A spin flip with a shift by `(1, 1)` maps the circuit to itself and `n_up` to `n - n_up`."""
    return 1 if 2 * n_up == n else 2


def displacements(lattice):
    """Shortest displacement `(x, y)` from the origin to every site. Among equally short ones, the largest."""
    images = lattice.cells[:, None] + np.array(list(product((-1, 0, 1), repeat=2))) @ lattice.supercell
    return [max(map(tuple, site.tolist()), key=lambda r: (-abs(r[0]) - abs(r[1]), r)) for site in images]


def observables(lattice, pairs):
    """The observables of `measured.csv` from a pair map in site order."""
    distance = np.abs(displacements(lattice)).sum(axis=1)
    parts = -circuit.staggering(lattice) * pairs
    staggered, doublons = parts[distance > 0].sum(), pairs[distance == 0].item() / 2
    return {
        "staggered": staggered,
        "doublons": doublons,
        "eta": doublons - staggered / 2,
        "distance1": parts[distance == 1].sum(),
        "distance2": parts[distance == 2].sum(),
        "beyond": parts[distance > 2].sum(),
        "bond_x": pairs[lattice.translate((1, 0))[0]],
        "bond_y": pairs[lattice.translate((0, 1))[0]],
    }


def main(cfg: Run):
    grid = {(name, twist, k): Point(periods=periods, twist=twist, n_up=k)
            for name, periods in CLUSTERS.items() for twist in product((1, -1), repeat=2) for k in range(9)}
    runs = sweep(grid.values(), compute, shard=cfg.shard, root=cfg.root)
    if not cfg.table:
        return
    done = dict(zip(grid, runs, strict=True))
    rows, places, checks = [], [], []
    for name, periods in CLUSTERS.items():
        lattice, maps = circuit.cluster(periods), []
        for twist in product((1, -1), repeat=2):
            parts = [(copies(lattice.n_sites, k), done[name, twist, k]) for k in range(9)]
            norm, energy = (sum(w * run.metrics[m] for w, run in parts) for m in ("norm", "energy"))
            arrays = [(w, run.load_arrays()) for w, run in parts]
            maps.append({program: sum(w * a[program] for w, a in arrays) for program in circuits()})
            before, after = (observables(lattice, maps[-1]["light-2"][t]) for t in (0, 2))
            checks.append((name, *twist, norm, energy, before["bond_x"], before["bond_y"], after["staggered"]))
        for program, (tau, _) in circuits().items():
            for t, pairs in enumerate(sum(m[program] for m in maps) / 4):
                rows += [(name, program, t, t * tau, key, value) for key, value in observables(lattice, pairs).items()]
                if program in SHOWN and np.isclose(t * tau, MEASURED).any():
                    places += [(name, "all", program, t, t * tau, *r, p) for r, p in zip(displacements(lattice), pairs, strict=True)]
        if name == "4x4":  # Fig. S24 of the paper has periodic boundaries and ends one step after the pulse
            for t, pairs in enumerate(maps[0]["light-2"][:4]):
                places += [(name, "periodic", "light-2", t, t * circuit.PULSE / 2, *r, p) for r, p in zip(displacements(lattice), pairs, strict=True)]
    write_rows(cfg.output / "circuits.csv", rows, "cluster circuit step time observable value".split())
    write_rows(cfg.output / "displacements.csv", places, "cluster boundaries circuit step time x y value".split())
    write_rows(cfg.output / "prepared.csv", checks, "cluster twist_1 twist_2 norm energy bond_x bond_y staggered_after_pulse".split())


if __name__ == "__main__":
    run_cli(Run, main)
