"""Variational ground states of the uniform chains of Fig. S5, with a check of the bond dimension.

usage: uniform_chains.py [--sizes 2 4 6 ...] [--output data]

Writes qpt_uniform_scaling.csv and, if the chain of 30 ions is included, qpt_uniform_bond_check.csv. Every point is solved twice:
with a state of even parity that is continued from one coupling to the next (`z2_sym`), and with a state without this symmetry
from several starting points that is projected onto even parity afterwards (`proj`). The state with the lower energy is the result.
"""

import argparse
from pathlib import Path
import time
from typing import Any

import numpy as np

from chains import BETA_OVER_NU, DATA, RabiHubbardTask, run, write

from gaussianx.models import rabi_hubbard as rh
from gaussianx.tn import solve_spin_boson_ngsmps_ground, spin_boson_observables, z2_projected_observables

TWO_PI = rh.TWO_PI
DEFAULT_MAX_ITER = 200
RERUN_MAX_ITER = 1000  # for projected states that stopped at DEFAULT_MAX_ITER
SIZES = (2, 4, 6, 8, 10, 12, 16, 20, 24, 30)
WINDOW = (0.9, 0.96, 1.00, 1.01, 1.02, 1.03, 1.04, 1.05, 1.06, 1.08, 1.12)  # couplings of the check with 30 ions


class UniformQPTChainTask(RabiHubbardTask):
    """One chain with hopping 26 kHz / |i-j|^3 and a lowest mode of 2 kHz."""

    n_sites: int = 8
    g_ratios: tuple[float, ...] = (
        0.2, 0.4, 0.6, 0.8, 0.9, 0.96, 1.00, 1.01, 1.02, 1.03, 1.04, 1.05, 1.06, 1.08, 1.12, 1.20, 1.30, 1.40, 1.50, 1.60,
    )
    z2_symmetric: bool = True
    max_bond: int = 24
    seed: int = 42  # of the random matrix product state for the first coupling
    max_iter: int = DEFAULT_MAX_ITER  # alternations between spins and phonons

    @property
    def slug(self) -> str:
        tag = "z2sym" if self.z2_symmetric else "proj"
        cap = "" if self.max_iter == DEFAULT_MAX_ITER else f"-it{self.max_iter}"
        return f"uniform-qpt-N{self.n_sites}-{tag}-chi{self.max_bond}-m{len(self.g_ratios)}-s{self.seed}{cap}"


def compute(task: UniformQPTChainTask) -> dict[str, Any]:
    t0 = time.perf_counter()
    N = task.n_sites
    chain = rh.rabi_hubbard_uniform_chain(N, 0.0)
    gc = chain.g_c_mf
    scale = float(N) ** (2.0 * BETA_OVER_NU)
    left, right = N // 2 - 1, N // 2
    if N == 2:
        half_pairs = ((0, 1),)
    elif N % 4 == 0:
        half_pairs = ((N // 4 - 1, 3 * N // 4 - 1), (N // 4, 3 * N // 4))
    else:  # the quarter points lie between two ions, so take the symmetric pair at distance N / 2
        i = (N - N // 2) // 2
        j = i + N // 2
        mirror = (N - 1 - j, N - 1 - i)
        half_pairs = ((i, j),) if i == mirror[0] else ((i, j), mirror)

    rows = []
    previous = None
    for ratio in task.g_ratios:
        system = chain.with_g(ratio * gc)
        shared = {"max_bond": task.max_bond, "max_iter": task.max_iter, "tol": 1e-7, "seed": task.seed}
        if task.z2_symmetric:
            result = solve_spin_boson_ngsmps_ground(system, z2_symmetric=True, init_state=previous, **shared)
            previous = result.value
            values, overlap = spin_boson_observables(result.value, system), 1.0
        else:
            result = solve_spin_boson_ngsmps_ground(system, z2_symmetric=False, multi_start=True, **shared)
            values, overlap = z2_projected_observables(result.value, system)
        center = float(abs(values.corr_xx[left, right]))
        half = float(np.mean([abs(values.corr_xx[i, j]) for i, j in half_pairs]))
        rows.append({
            "n_sites": N,
            "branch": "z2_sym" if task.z2_symmetric else "proj",
            "g_over_gc": float(ratio),
            "g_khz": float(ratio * gc / TWO_PI),
            "gc_mf_khz": float(gc / TWO_PI),
            "energy": float(values.energy),
            "sz_mean": float(np.mean(np.asarray(values.sigma_z))),
            "C_center": center,
            "C_center_scaled": center * scale,
            "C_half": half,
            "C_half_scaled": half * scale,
            "n_col0": float(values.n_collective[0]),
            "parity_overlap": float(overlap),
            "iterations": int(result.steps),
            "converged": int(bool(result.converged)),
            "residual": float(result.residual),
        })
    return {"rows": rows, "wall_s": time.perf_counter() - t0}


def both_states(**settings: Any) -> list[dict[str, Any]]:
    """Rows of the symmetric and of the projected state. A projected point that stopped at the limit of iterations is solved again."""
    rows = []
    for symmetric in (True, False):
        task = UniformQPTChainTask(z2_symmetric=symmetric, **settings)
        for row in run(task, compute)["rows"]:
            row = {**row, "seed": task.seed}
            if not symmetric and not int(row["converged"]):
                again = UniformQPTChainTask(n_sites=task.n_sites, g_ratios=(float(row["g_over_gc"]),), z2_symmetric=False, max_bond=task.max_bond, seed=task.seed, max_iter=RERUN_MAX_ITER)
                row = {**row, **run(again, compute)["rows"][0]}
            rows.append(row)
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sizes", type=int, nargs="+", default=SIZES, help="numbers of ions")
    parser.add_argument("--output", type=Path, default=DATA, help="folder of the tables")
    args = parser.parse_args()
    rows = [row for n in args.sizes for row in both_states(n_sites=n)]
    rows.sort(key=lambda r: (r["n_sites"], r["g_over_gc"], r["branch"]))
    write(args.output, "qpt_uniform_scaling.csv", rows)
    if 30 in args.sizes:
        check = [{**r, "max_bond": 24} for r in rows if r["n_sites"] == 30 and r["g_over_gc"] in WINDOW]
        for bond, seed in ((32, 42), (48, 42), (24, 7)):
            check += [{**r, "max_bond": bond} for r in both_states(n_sites=30, g_ratios=WINDOW, max_bond=bond, seed=seed)]
        write(args.output, "qpt_uniform_bond_check.csv", check)


if __name__ == "__main__":
    main()
