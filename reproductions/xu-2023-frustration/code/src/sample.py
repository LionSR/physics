r"""Sample the mixture of Gaussian states for the half-filled Hubbard model between the square and the triangular lattice.

Eq. (13) of Cruz, Cirac and Wild, arXiv:2611.19313, replaces the evolution of every occupation state to half the inverse
temperature by the best Slater determinant. The squared norm of this state is its weight in the mixture. The Markov chains move
through the occupation states with 64 atoms on 8 x 8 sites and any number of up spins. Every determinant contributes the product
of two spins along the axis of the occupation states (`longitudinal`) and its average over all directions (`rotated`).
"""
import sys
from math import ceil, log
from pathlib import Path

import jax
import jax.numpy as jnp
import numpy as np
import xarray as xr

import gaussianx as ng
from gaussianx import experiment as ex
from gaussianx.models import hubbard_sampling, hubbard_thermal
from gaussianx.observable import sampling

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "figure-reproduction"))
from compare import CUTS, DISPLACEMENTS, L, MAPS, PARAMETERS, PATH, THEORIES, Z, orbit, transform

# One displacement for every class under inversion and exchange of the axes, the only symmetries with a single hopping diagonal.
BONDS = (
    (1, 0), (1, 1), (2, 0), (2, 1), (1, -1), (2, 2),
    *((x, y) for x in range(3, L // 2 + 1) for y in range(x + 1)),
    *((x, -y) for x in range(2, L // 2 + 1) for y in range(1, x + 1)),
)
NAMES = [f"{kind}_{x}_{y}" for kind in THEORIES for x, y in BONDS]
NAMES += ["single", "staggered", "energy", "log_weight", "initial_doubles", "imbalance_squared"]
CHUNK = 1024
"""Proposals between two checkpoints."""


class Point(ex.Config):
    """Two chains for one lattice, the first with an ordered and the second with a random start. Energies are in units of t."""

    tp: float
    U: float
    T: float
    seed: int
    L: int = L
    dt: float = 1 / 32
    burn: int = 4096
    """Discarded proposals."""
    half: int = 8192
    """Proposals in each of the two halves of a chain."""
    chains: int = 2
    block: int = 16
    moves: int = 24
    pair_probability: float = 0.25
    cluster_probability: float = 0.25
    staggered_probability: float = 0.10


class Options(ex.Config):
    """Sample one shard of the 60 pairs of chains."""

    root: Path = Path("runs/frustration")
    """Folder of the chains."""
    shard: tuple[int, int] = (0, 1)
    output: Path | None = None
    """Folder for the tables estimates.csv and cuts.csv, which need all chains."""
    short: bool = False
    """Two short chains for t'/t = 0.97 with a coarse time step, as a test."""


def grid(short=False):
    if short:
        yield Point(0.97, *PARAMETERS[0.97], seed=1, dt=1 / 8, burn=1024, half=1024)
        return
    # The lattice without a map has the last range of seeds.
    for i, tp in enumerate((*MAPS, 0.26)):
        for j in range(12):
            yield Point(tp, *PARAMETERS[tp], seed=735001 + 10_000 * i + j)


def model(size, U, tp):
    """Periodic lattice, Hamiltonian, and the pairs of sites whose correlations are measured."""
    lattice = ng.lattice.PeriodicLattice.square(size, size)
    H = ng.operator.Hubbard.triangular(lattice, U=U, t_prime=tp, t=1.0)
    return lattice, H, hubbard_thermal.Neighborhood.create(lattice, BONDS, square=False)


def proposals(U, T):
    """Settings of the proposals that depend on the interaction and the temperature."""
    return dict(exchange=0.72 / (U * T), penalty=2 * log(U) + 1.2)


def compute(cfg, run):
    """Run the chains with a separate random key for every block, and save them after every `CHUNK` proposals."""
    lattice, H, sites = model(cfg.L, cfg.U, cfg.tp)
    initial = hubbard_sampling.initial_occupations(lattice.sublattice_signs(), cfg.L**2, cfg.chains, cfg.seed)
    n = ceil(0.5 / (cfg.T * cfg.dt))
    steps = jnp.full((1, max(n, ceil(10 / cfg.dt))), 0.5 / (cfg.T * n))
    counts = jnp.array([n], dtype=jnp.int32)
    key = jax.random.key(cfg.seed)
    if cfg.burn % CHUNK or cfg.half % CHUNK or CHUNK % cfg.block or cfg.block % 2:
        raise ValueError("The numbers of proposals must fit into each other.")
    n_burn, n_measure = cfg.burn // CHUNK, 2 * cfg.half // CHUNK
    shape = (n_measure, cfg.chains, 2, len(NAMES))
    blank = sampling.ChainSummary(np.zeros(shape), np.zeros(shape), np.zeros(shape[:3]), np.ones(shape[:2], dtype=bool),
                                  np.zeros((n_measure, *initial.shape), dtype=initial.dtype))

    def advance(state):
        i, occupations, collected = state
        parts = []
        for j in range(i * CHUNK // cfg.block, (i + 1) * CHUNK // cfg.block):
            out = hubbard_sampling.sample(
                jax.random.fold_in(key, j), H, occupations, sites, steps, counts, burn=0, half=cfg.block // 2, moves=cfg.moves,
                pair_probability=cfg.pair_probability, cluster_probability=cfg.cluster_probability,
                staggered_probability=cfg.staggered_probability, **proposals(cfg.U, cfg.T))
            occupations = out.final_state
            parts.append(out)
        group = sampling.merge_blocks(jax.tree.map(lambda *xs: np.stack(xs), *parts), cfg.block // 2)
        if not group.finite.all() or not (group.final_state.sum(axis=(1, 2)) == cfg.L**2).all():
            raise ArithmeticError("Nonfinite weights or a change of the number of atoms.")
        if i >= n_burn:
            for field, part in zip(collected, group, strict=True):
                field[i - n_burn] = part
        return i + 1, group.final_state, collected

    _, _, chunks = run.checkpointed((0, initial, blank), advance, lambda s: s[0] == n_burn + n_measure)
    out = sampling.merge_blocks(chunks, CHUNK // 2)
    dims = ("chain", "half", "observable")
    ex.write_arrays(run.arrays_path, xr.Dataset(
        {"mean": (dims, out.mean), "variance": (dims, out.variance)},
        coords={"chain": np.arange(cfg.chains), "half": [1, 2], "observable": NAMES},
        attrs={"units": "t = 1, total energy, spin products in units of (2 S^z)^2"}))
    return dict(n_steps=n, move_rate=float(out.move_rate.mean()))


def summaries(tp, chain_means, max_rhat, spin_explored):
    """Rows of both tables for one lattice. The structure factor is computed for every chain, which keeps the correlated errors."""
    U, T = PARAMETERS[tp]
    n = len(chain_means)
    if not np.isfinite(chain_means).all() or not np.isfinite(max_rhat):
        raise ArithmeticError("Nonfinite averages.")
    pairs = [orbit(*d) for d in DISPLACEMENTS]
    estimates, cuts = [], []
    for k, theory in enumerate(THEORIES):
        columns = {d: k * len(BONDS) + i for i, d in enumerate(BONDS)}
        columns[0, 0] = NAMES.index("single")
        maps = chain_means[:, [columns[d] for d in pairs]]
        if theory == "longitudinal":
            peak = maps @ (-1.0) ** DISPLACEMENTS.sum(axis=1)
            np.testing.assert_allclose(peak, chain_means[:, NAMES.index("staggered")], atol=3e-9, rtol=0.0)
        for x, y in sorted(set(pairs)):
            values = chain_means[:, columns[x, y]]
            estimates.append(dict(theory=theory, tp=tp, U=U, T=T, dx=x, dy=y, prediction=values.mean(), mc_se=values.std(ddof=1) / np.sqrt(n),
                                  chains=n, max_rhat=max_rhat, spin_explored=spin_explored))
        if tp in CUTS:
            curve = transform(DISPLACEMENTS, maps, PATH, periodic=True)
            cuts.extend(dict(theory=theory, tp=tp, z=z, prediction=values.mean(), mc_se=values.std(ddof=1) / np.sqrt(n))
                        for z, values in zip(Z, curve.T, strict=True))
    return estimates, cuts


def export(runs, folder):
    """Pool the chains of every lattice and write both tables."""
    records = ex.records(runs)
    estimates, cuts = [], []
    for tp in PARAMETERS:
        data = [run.load_arrays() for run, row in zip(runs, records, strict=True) if row["tp"] == tp]
        if not data:
            continue
        mean, var = (np.concatenate([a[k] for a in data]) for k in ("mean", "variance"))
        max_rhat = sampling.split_rhat(mean, var, records[0]["half"]).max()
        # In both halves, at least two chains of either start must have visited states with unequal numbers of up and down spins.
        imbalance = mean[..., NAMES.index("imbalance_squared")] > 0
        explored = min(imbalance[j::2].sum(axis=0).min() for j in (0, 1)) >= 2
        rows = summaries(tp, mean.mean(axis=1), max_rhat, explored)
        estimates.extend(rows[0])
        cuts.extend(rows[1])
    ex.write_rows(folder / "estimates.csv", estimates)
    ex.write_rows(folder / "cuts.csv", cuts)


def main(options: Options):
    if options.output and options.shard != (0, 1):
        raise ValueError("The tables need the complete scan.")
    with jax.enable_x64():
        runs = ex.sweep(grid(options.short), compute, root=options.root, shard=options.shard)
        if options.output:
            export(runs, options.output)


if __name__ == "__main__":
    ex.run_cli(Options, main)
