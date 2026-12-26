"""Sample the Heisenberg antiferromagnet with loops.jl and average the correlations to spin.csv, errors.csv and thermometer.csv."""

from contextlib import ExitStack
from hashlib import sha256
from pathlib import Path
import os
import subprocess

import jax
import numpy as np
import pandas as pd

from gaussianx import experiment as ex
from gaussianx.lattice import rectangular_hopping
from gaussianx.models.hubbard_exchange import spin_products
from gaussianx.observable.sampling import estimate_chains

SCRIPT = Path(__file__).resolve().parent / "loops.jl"
PROJECT = Path(__file__).resolve().parents[2] / "environment/julia"
THEORIES = ("heisenberg", "dressed")  # without and with virtual hops in the measured spin
U = 8.3
TEMPERATURES = (0.046, 0.1, 0.15, 0.25)  # keep the dependence on distance and use two lattices
SCAN = sorted({i / 100 for i in range(1, 26)} | set(TEMPERATURES))
Y, X = (np.indices((21, 21)) - 10).reshape(2, -1)
D2 = X**2 + Y**2
WEDGE = (X >= Y) & (Y >= 0) & (D2 <= 100)
SHELLS = np.unique(D2[(D2 > 0) & (D2 <= 81)])
RADIAL = D2[:, None] == SHELLS
RADIAL = RADIAL / RADIAL.sum(axis=0)
DISK = np.where(D2 <= 36, (-1) ** D2, 0) / 113


class Chain(ex.Config):
    cells: int
    temperature: float
    seed: int
    warmup: int
    script_sha256: str
    u_over_t: float = U
    blocks: int = 32
    width: int = 128


class Options(ex.Config):
    """Sample the 240 chains of the plan, or one shard of them. With --output, average all chains to the three tables."""

    root: Path = Path("runs/cooling")
    """Folder of the finished chains. A chain that is already there is not repeated."""
    shard: tuple[int, int] = (0, 1)
    """Compute only part I of N of the plan."""
    output: Path | None = None
    """Folder for spin.csv, errors.csv and thermometer.csv."""


def grid():
    """The four temperatures with a dependence on distance use both lattices, the others only 2,048 spins."""
    checksum = sha256(SCRIPT.read_bytes()).hexdigest()
    for t in SCAN:
        if t in TEMPERATURES:
            sizes = (16, 32)
            warmup = 1024
        else:
            sizes = (32,)
            warmup = 4096 if t <= 0.04 else 2048 if t <= 0.08 else 1024
        for size in sizes:
            base = 97100000 + 10 * size + TEMPERATURES.index(t) if t in TEMPERATURES else 97200000 + round(100 * t)
            for seed in range(base, base + 8000, 1000):
                yield Chain(cells=size, temperature=t, seed=seed, warmup=warmup, script_sha256=checksum)


def compute(cfg, run, worker):
    """Run one chain in the Julia process and store its averages over consecutive blocks."""
    import xarray as xr

    tj = cfg.temperature * cfg.u_over_t / 4
    args = (cfg.cells, cfg.seed, cfg.warmup, cfg.blocks, cfg.width, tj, 10)
    worker.stdin.write((" ".join(map(str, args)) + "\n").encode())
    worker.stdin.flush()
    n = cfg.blocks * (2 * len(X) + 1)
    table = np.frombuffer(worker.stdout.read(8 * n), dtype=np.float64).reshape(cfg.blocks, -1)
    spin = table[:, :-1].reshape(cfg.blocks, 2, len(X))
    if not np.isfinite(table).all() or np.max(abs(spin)) > 1 or (spin[:, 1] * (-1) ** D2 < 0).any() or (spin[:, :, D2 == 0] != 1).any():
        raise ArithmeticError("Invalid spin products.")
    coords = np.arange(-10, 11)
    ds = xr.Dataset(
        data_vars={
            "spin": (("block", "estimator", "dy", "dx"), spin.reshape(cfg.blocks, 2, 21, 21), {"units": "4 Sz Sz"}),
            "energy": ("block", table[:, -1], {"units": "J per spin"}),
        },
        coords={"block": np.arange(cfg.blocks), "estimator": ["direct", "loop"], "dx": coords, "dy": coords},
        attrs={"T_over_J": tj},
    )
    ex.write_arrays(run.arrays_path, ds)
    return {"energy_per_spin_J": float(table[:, -1].mean())}


def with_virtual_hops(c):
    """Correlations without and with virtual hops, in this order, for displacements of up to nine sites."""
    with jax.enable_x64():
        h = rectangular_hopping((21, 21)) / U
        corrected = spin_products(c, h, origin=len(D2) // 2).equal_time
        return np.stack((c, corrected), axis=-2)


def moments(sums):
    """Squared staggered moment without and with virtual hops, from three averages over the disk."""
    m, shifted, nearest = np.moveaxis(sums, -1, 0)
    return np.stack((m, m + (8 / U**2) * (shifted - m + (1 + nearest) / 113)), axis=-1)


def radial_statistics(samples):
    """Average over the symmetries of the square, with errors from eight chains."""
    a = samples.reshape(8, 2, 16, 2, 21, 21).mean(axis=2)
    a = (a + a[..., ::-1]) / 2
    a = (a + a[..., ::-1, :]) / 2
    a = (a + a.swapaxes(-1, -2)) / 2
    a = a.reshape(8, 2, 2, -1)
    radial = with_virtual_hops(a) @ RADIAL
    direct, loop = radial[:, :, 0], radial[:, :, 1]
    means = loop.mean(axis=1)
    stats = dict(
        mean=means.mean(axis=0),
        mc_se=means.std(axis=0, ddof=1) / np.sqrt(8),
        shift=(loop[:, 1] - loop[:, 0]).mean(axis=0),
        direct=(direct - loop).mean(axis=(0, 1)),
    )
    return a[:, :, 1].mean(axis=(0, 1)), stats


def disk_statistics(sums):
    """The moment of both theories in every block, with the errors and diagnostics of eight chains."""
    m = moments(sums)
    info = estimate_chains(m[:, :, 1].swapaxes(-1, -2))
    direct = (m[:, :, 0] - m[:, :, 1]).mean(axis=(0, 1))
    row = dict(zip(("moment", "shifted", "nearest"), sums[:, :, 1].mean(axis=(0, 1)), strict=True))
    for k, theory in enumerate(THEORIES):
        row.update({
            theory + "_se": info.se[k],
            theory + "_shift": info.half_shift[k],
            theory + "_direct": direct[k],
            theory + "_rhat": info.rhat[k],
            theory + "_share": info.variance_share[k],
        })
    return row


def export(folder, profiles, scan):
    maps, errors = [], []
    for t in TEMPERATURES:
        c, stats = profiles[t, 32]
        stats["size"] = stats["mean"] - profiles[t, 16][1]["mean"]
        maps.append(pd.DataFrame(dict(T=t, dx=X[WEDGE], dy=Y[WEDGE], C=c[WEDGE])))
        for k, theory in enumerate(THEORIES):
            errors.append(pd.DataFrame(dict(T=t, theory=theory, d2=SHELLS, **{key: vals[k] for key, vals in stats.items() if key != "mean"})))
    ex.write_rows(folder / "spin.csv", pd.concat(maps, ignore_index=True))
    ex.write_rows(folder / "errors.csv", pd.concat(errors, ignore_index=True))
    ex.write_rows(folder / "thermometer.csv", [dict(T=t, **scan[t]) for t in SCAN])


def collect(runs, folder):
    records = pd.DataFrame(ex.records(runs))
    if len(records) != 240 or not records.seed.is_unique:
        raise ValueError("Expected 240 independent chains.")
    with jax.enable_x64():
        h = np.asarray(rectangular_hopping((21, 21)))
    weights = np.stack((DISK, h**2 @ DISK / 4, (D2 == 1) / 4), axis=1)
    profiles, scan = {}, {}
    for (t, size), indices in records.groupby(["temperature", "cells"]).indices.items():
        spin = np.stack([runs[i].load_arrays()["spin"] for i in indices]).reshape(8, 32, 2, -1)
        if t in TEMPERATURES:
            profiles[t, size] = radial_statistics(spin)
        if size == 32:
            scan[t] = disk_statistics(spin @ weights)
    export(folder, profiles, scan)


def report(runs):
    """Correlation of nearest neighbours in every finished chain."""
    for r, run in zip(ex.records(runs), runs):
        blocks = run.load_arrays()["spin"][:, 1].reshape(r["blocks"], -1)[:, D2 == 1].mean(axis=1)
        error = blocks.std(ddof=1) / np.sqrt(len(blocks))
        print(f"T/t = {r['temperature']:g}, {2 * r['cells'] ** 2} spins, seed {r['seed']}: C(1) = {blocks.mean():.4f}({1e4 * error:.0f})")


def main(opt):
    if opt.output is not None and opt.shard != (0, 1):
        raise ValueError("Collect the full grid without sharding.")
    worker = None
    with ExitStack() as stack:

        def evaluate(cfg, run):
            nonlocal worker
            if worker is None:
                julia = os.environ.get("JULIA", "julia")
                cmd = [julia, f"--project={PROJECT}", "--startup-file=no", "--threads=1", "--heap-size-hint=1G", str(SCRIPT)]
                worker = stack.enter_context(subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE))
            return compute(cfg, run, worker)

        runs = ex.sweep(grid(), evaluate, root=opt.root, shard=opt.shard)
    if opt.output is not None:
        collect(runs, opt.output)
    else:
        report(runs)


if __name__ == "__main__":
    ex.run_cli(Options, main)
