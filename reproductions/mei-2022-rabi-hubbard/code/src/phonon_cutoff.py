"""Ground states by the density-matrix renormalization group (DMRG) with a limit on the number of phonons per ion.

usage: phonon_cutoff.py [cutoffs line] [--shard i n] [--workers k] [--output data]

    cutoffs   ten ions at 6 kHz and 30 ions of a uniform chain at 1.6 times the critical coupling of the mean field,
              with at most 10 to 40 phonons per ion                                                     phonon_cutoff.csv
    line      ten ions at the measured couplings of Fig. 2(a) and at 6 kHz, with at most 10 or 24
              phonons per ion and the lowest mode at 2 kHz, as the paper states. At 6 kHz also 9, 11
              and 30 phonons, and at 5.0055 kHz a check of the bond dimension and of the start          dmrg_ten_ions.csv

The published calculation keeps at most ten phonons per ion. Every site of the matrix product state is a spin or a phonon mode.
With `--shard i n` the program computes every n-th point only and writes no table. A later run without it collects all points.
"""

import argparse
from pathlib import Path

import jax
import numpy as np

from chains import DATA, MEASURED, RUNS, rabi_hubbard_qpt_experiment, shift_to, write

from gaussianx.experiment import Config, records, sweep
from gaussianx.models.rabi_hubbard import RabiHubbardSystem, rabi_hubbard_uniform_chain
from gaussianx.operator.terms import OperatorSum, local_spin_word
from gaussianx.tn.mpo_builder import build_mpo, random_mps
from gaussianx.tn.observables import MPSTransfer
from gaussianx.tn.quimb_backend import solve_dmrg2
from gaussianx.tn.sites import BosonSite, SpinSite

SX = np.array([[0.0, 1.0], [1.0, 0.0]])
SZ = np.diag([1.0, -1.0])


class Point(Config):
    """One chain at its largest coupling."""

    chain: str
    n_sites: int
    cutoff: int  # largest phonon number on each ion
    max_bond: int = 30
    seed: int = 1


class LinePoint(Config):
    """Ten ions at one coupling."""

    g_khz: float
    cutoff: int
    max_bond: int = 30
    seed: int = 1
    lowest_mode_khz: float = 2.0


def hamiltonian(system: RabiHubbardSystem, boson: BosonSite) -> OperatorSum:
    """The chain with the spin of ion `i` on site `2 i` and its phonon on site `2 i + 1`."""
    n = system.n_sites
    ion = np.arange(n)
    omega = np.asarray(system.Omega)
    left, right = np.nonzero(~np.eye(n, dtype=bool))
    create, destroy, x, number = (np.asarray(boson.op(k)) for k in ("a_dag", "a", "x", "n"))
    # Both factors of the coupling share one array, so sigma^x is padded to the phonon dimension.
    sx = np.zeros_like(x)
    sx[:2, :2] = SX

    def word(sites, *ops, coeff):
        ops = np.broadcast_to(np.stack(ops), (len(coeff), len(ops), *ops[0].shape))
        return local_spin_word(np.stack(sites, axis=1), ops, coeff)

    return OperatorSum((
        word([2 * ion], SZ, coeff=np.asarray(system.omega_0) / 2),
        word([2 * ion + 1], number, coeff=np.diag(omega)),
        word([2 * left + 1, 2 * right + 1], create, destroy, coeff=omega[left, right]),
        word([2 * ion, 2 * ion + 1], sx, x, coeff=np.asarray(system.g)),
    ))


def pairs(n: int, calibrated: bool) -> dict[str, list[tuple[int, int]]]:
    """Ion pairs, counted from zero, of Figs. 2(a) to 2(e), or of the central and the half-chain curves of Fig. S5."""
    if calibrated:
        return {str(d): [((n - d) // 2, (n + d) // 2)] for d in range(1, 6)}
    left = (n - n // 2) // 2
    half = {(left, left + n // 2), (n - 1 - left - n // 2, n - 1 - left)}
    return {"center": [(n // 2 - 1, n // 2)], "half": sorted(half)}


def solve(system: RabiHubbardSystem, cfg: Point | LinePoint, chosen: dict[str, list[tuple[int, int]]]) -> dict:
    """Energy, largest phonon number of an ion, largest weight of the last phonon level, and |<sx sx>| of the chosen pairs.

    At strong coupling DMRG ends in one of the two almost degenerate states with a mean spin along x. The product <sx sx> is
    then the correlation of their superposition with even parity, whose mean spin along x vanishes.
    """
    n = system.n_sites
    boson = BosonSite(cfg.cutoff)
    sites = [SpinSite(pauli=True), boson] * n
    result = solve_dmrg2(
        build_mpo(hamiltonian(system, boson), sites), bond_dims=[8, 16, cfg.max_bond], max_sweeps=60, tol=1e-6,
        p0=random_mps(sites, bond_dim=4, seed=cfg.seed),
    ).checked()
    transfer = MPSTransfer.from_mps(result.value)
    spin = [SX, None] * n
    top = np.zeros(boson.dim)
    top[-1] = 1.0
    occupations = np.real(transfer.local([[None, np.arange(boson.dim)] * n]))[0]
    tail = np.real(transfer.local([[None, top] * n]))[0]
    product = np.abs(np.real(transfer.pairs([spin], [spin])[0, 0])[::2, ::2])
    return {
        "energy": float(result.objective),
        "max_phonons": float(occupations.max()),
        "top_level_weight": float(tail.max()),
        "correlation": {k: float(np.mean([product[p] for p in v])) for k, v in chosen.items()},
    }


def compute(cfg: Point, run) -> dict:
    with jax.enable_x64():
        if cfg.chain == "calibrated":
            system = rabi_hubbard_qpt_experiment(cfg.n_sites, 2 * np.pi * 6.0)
        else:
            system = rabi_hubbard_uniform_chain(cfg.n_sites, 0.0)
            system = system.with_g(1.6 * system.g_c_mf)
        return solve(system, cfg, pairs(cfg.n_sites, cfg.chain == "calibrated"))


def compute_line(cfg: LinePoint, run) -> dict:
    with jax.enable_x64():
        system = rabi_hubbard_qpt_experiment(10, 2 * np.pi * cfg.g_khz, trap_shift_khz=shift_to(10, cfg.lowest_mode_khz))
        return {"gc_mf_khz": float(system.g_c_mf / (2 * np.pi)), **solve(system, cfg, pairs(10, True))}


CUTOFFS = [
    *(Point(chain="calibrated", n_sites=10, cutoff=c) for c in (10, 14, 20, 30)),
    Point(chain="calibrated", n_sites=10, cutoff=10, max_bond=48),
    Point(chain="calibrated", n_sites=10, cutoff=10, seed=2),
    *(Point(chain="uniform", n_sites=30, cutoff=c) for c in (10, 14, 20, 30, 40)),
    Point(chain="uniform", n_sites=30, cutoff=10, max_bond=48),
]
LINE = [
    *(LinePoint(g_khz=g, cutoff=c) for c in (10, 24) for g in (*MEASURED, 6.0)),
    *(LinePoint(g_khz=6.0, cutoff=c) for c in (9, 11, 30)),
    LinePoint(g_khz=5.0055, cutoff=24, max_bond=40),
    LinePoint(g_khz=5.0055, cutoff=24, seed=2),
]
TABLES = {
    "cutoffs": ("phonon_cutoff.csv", CUTOFFS, compute, ("chain", "n_sites", "cutoff", "max_bond", "seed", "energy", "max_phonons", "top_level_weight")),
    "line": ("dmrg_ten_ions.csv", LINE, compute_line,
             ("g_khz", "cutoff", "max_bond", "seed", "lowest_mode_khz", "gc_mf_khz", "energy", "max_phonons", "top_level_weight")),
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("tables", nargs="*", metavar="table", help="cutoffs or line (default: both)")
    parser.add_argument("--shard", type=int, nargs=2, metavar=("i", "n"), help="compute only the points of shard i of n")
    parser.add_argument("--workers", type=int, default=1, help="number of processes")
    parser.add_argument("--output", type=Path, default=DATA, help="folder of the tables")
    args = parser.parse_args()
    if unknown := set(args.tables) - set(TABLES):
        parser.error(f"unknown table: {', '.join(sorted(unknown))}")
    for name in args.tables or TABLES:
        file, grid, function, shared = TABLES[name]
        runs = sweep(grid, function, root=RUNS, workers=args.workers, shard=tuple(args.shard) if args.shard else None)
        if args.shard:
            continue
        write(args.output, file, [
            {**{k: record[k] for k in shared}, "pair": key.removeprefix("correlation."), "correlation": value}
            for record in records(runs) for key, value in record.items() if key.startswith("correlation.")
        ])


if __name__ == "__main__":
    main()
