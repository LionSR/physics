"""Spins and phonons after the coupling is switched on (Figs. 3 and S8 to S10), and the ramp of two ions (Fig. S7).

usage: dynamics.py [exact2 exact4 cutoffs larger harmonic variational2 variational4 variational16 ramp] [--output data]

    exact2          two ions, exact                                          exact_dynamics_n2.csv
    exact4          four ions, exact in a basis of collective modes          exact_dynamics_n4.csv
    cutoffs         four ions, at most 6, 8 or 10 phonons per ion            exact_dynamics_n4_cutoff_s8.csv
    larger          four ions at 6 kHz in a larger basis of modes, also
                    with a shifted trap frequency                            exact_dynamics_n4_larger_basis.csv
    harmonic        4 and 16 ions, spins replaced by oscillators             hp_dynamics_n4_n16.csv
    variational2    two ions, variational state                              td_ngsmps_n2.csv
    variational4    four ions, variational state                             td_ngsmps_n4.csv
    variational16   16 ions, variational state                               td_ngsmps_n16.csv, td_ngsmps_n16_collective.csv
    ramp            two ions, exact, coupling ramped up and down             adiabatic_quench_n2_fock.csv
"""

import argparse
from pathlib import Path
import time
from typing import Any

import jax.numpy as jnp
import numpy as np

from chains import DATA, RabiHubbardTask, rabi_hubbard_dynamics_experiment, rabi_hubbard_qpt_experiment, run, write

from gaussianx.models import rabi_hubbard as rh
from gaussianx.tn import evolve_spin_boson_td_ngsmps

TWO_PI = rh.TWO_PI


class ExactDynamicsTask(RabiHubbardTask):
    """Exact evolution of two or four ions in a truncated Fock space. `mode_cutoffs` are numbers of levels."""

    n_sites: int = 2
    g_khz: float = 7.0
    t_max: float = 0.4
    n_steps: int = 200
    mode_basis: str = "local"
    mode_cutoffs: tuple[int, ...] = (12, 12)
    compute_entanglement: bool = True

    @property
    def slug(self) -> str:
        levels = "x".join(str(c) for c in self.mode_cutoffs)
        entropy = "-ent" if self.compute_entanglement else ""
        return f"exact-dyn-N{self.n_sites}-g{self.g_khz:.1f}-{self.mode_basis}-{levels}-t{int(round(self.t_max * 1e3))}{entropy}"


class ShiftedDynamicsTask(ExactDynamicsTask):
    """The same evolution after a shift of the trap frequency, which moves all modes."""

    trap_shift_khz: float = 0.0

    @property
    def slug(self) -> str:
        return f"{super().slug}-shift{self.trap_shift_khz:+.2f}"


class HolsteinPrimakoffTask(RabiHubbardTask):
    """Linear equations of motion after the spins are replaced by oscillators."""

    n_sites: int = 4
    g_khz: float = 1.0
    t_max: float = 0.4
    n_steps: int = 200

    @property
    def slug(self) -> str:
        return f"hp-N{self.n_sites}-g{self.g_khz:.1f}-n{self.n_steps}"


class AdiabaticQuenchN2FockTask(RabiHubbardTask):
    """Two ions while the coupling rises for `t_total_ms / 2` and returns along the same path."""

    g_peak_khz: float = 5.4
    trap_shift_khz: float = 0.0
    t_total_ms: float = 2.0
    tau_ms: float = 1.0
    n_steps: int = 200
    mode_cutoffs: tuple[int, int] = (48, 8)

    @property
    def slug(self) -> str:
        return f"adiabatic-fock-N2-gp{self.g_peak_khz:.2f}-shift{self.trap_shift_khz:+.2f}-n{self.n_steps}"


class TDNGSMPSDynamicsTask(RabiHubbardTask):
    """Evolution of the variational state."""

    n_sites: int = 4
    g_khz: float = 6.0
    t_max: float = 0.4
    n_steps: int = 200
    max_bond: int = 24
    boson_substeps: int = 4
    integrator: str = "strang"
    mpo_cutoff: float = 1e-9
    tdvp_cutoff: float = 1e-10

    @property
    def slug(self) -> str:
        return f"td-ngsmps-N{self.n_sites}-g{self.g_khz:.1f}-{self.integrator}-n{self.n_steps}-chi{self.max_bond}"


def exact(task: ExactDynamicsTask) -> dict[str, Any]:
    t0 = time.perf_counter()
    N, local = task.n_sites, task.mode_basis == "local"
    shift = {"trap_shift_khz": task.trap_shift_khz} if isinstance(task, ShiftedDynamicsTask) else {}
    result = rh.exact_rabi_hubbard_fock_dynamics(
        rabi_hubbard_dynamics_experiment(N, TWO_PI * task.g_khz, **shift), t_max=task.t_max, n_steps=task.n_steps, mode_basis=task.mode_basis,
        mode_cutoffs=task.mode_cutoffs, krylov_m=24 if local and N == 4 else 28, compute_entanglement=task.compute_entanglement,
    )
    times_us = np.asarray(result.times) * 1e3
    sz, n_local, n_collective = (np.asarray(x) for x in (result.sigma_z, result.n_local, result.n_collective))
    energy, tail = np.asarray(result.energy), np.asarray(result.cutoff_tail)
    entropy = None if result.entanglement_bits is None else np.asarray(result.entanglement_bits)
    mid = N // 2 - 1
    rows = [{
        "n_sites": N,
        "g_khz": float(task.g_khz),
        **shift,
        "mode_basis": task.mode_basis,
        "cutoffs": "x".join(str(c) for c in task.mode_cutoffs),
        "n_cut": int(task.mode_cutoffs[0] - 1) if local else -1,
        "t_us": float(times_us[k]),
        "sz_edge": float(sz[k, 0]),
        "sz_mid": float(sz[k, mid]),
        "n_loc_edge": float(n_local[k, 0]),
        "n_loc_mid": float(n_local[k, mid]),
        "S_bits": None if entropy is None else float(entropy[k]),
        "energy": float(energy[k]),
        "cutoff_tail": float(tail[k]),
        **{f"n_col_{m}": float(n_collective[k, m]) for m in range(N)},
    } for k in range(times_us.size)]
    return {"rows": rows, "dim": int(result.space.dim), "max_tail": float(np.max(tail)), "max_dE": float(np.max(np.abs(energy - energy[0]))), "wall_s": time.perf_counter() - t0}


def harmonic(task: HolsteinPrimakoffTask) -> dict[str, Any]:
    t0 = time.perf_counter()
    N = task.n_sites
    times = np.linspace(0.0, task.t_max, task.n_steps + 1)
    result = rh.holstein_primakoff_dynamics(rabi_hubbard_dynamics_experiment(N, TWO_PI * task.g_khz), times)
    sz, n_local = np.asarray(result.sigma_z), np.asarray(result.n_local)
    mid = N // 2 - 1
    rows = [{
        "n_sites": N,
        "g_khz": float(task.g_khz),
        "t_us": float(times[k] * 1e3),
        "sz_edge": float(sz[k, 0]),
        "sz_mid": float(sz[k, mid]),
        "n_loc_edge": float(n_local[k, 0]),
        "n_loc_mid": float(n_local[k, mid]),
        "max_real_eig": float(result.max_real_eig),
        "unstable": int(result.unstable),
    } for k in range(times.size)]
    return {"rows": rows, "max_real_eig": float(result.max_real_eig), "unstable": bool(result.unstable), "wall_s": time.perf_counter() - t0}


def variational(task: TDNGSMPSDynamicsTask) -> dict[str, Any]:
    t0 = time.perf_counter()
    N = task.n_sites
    result = evolve_spin_boson_td_ngsmps(
        rabi_hubbard_dynamics_experiment(N, TWO_PI * task.g_khz), t_max=task.t_max, n_steps=task.n_steps, max_bond=task.max_bond,
        boson_substeps=task.boson_substeps, integrator=task.integrator, mpo_cutoff=task.mpo_cutoff, tdvp_cutoff=task.tdvp_cutoff, z2_symmetric=True,
    )
    times_us = np.asarray(result.times) * 1e3
    sz, n_local, n_collective = (np.asarray(x) for x in (result.sigma_z, result.n_local, result.n_collective))
    energy, entropy, bond, purity = (np.asarray(x) for x in (result.energy, result.spin_entropy_bits, result.max_bond, result.purity_defect))
    mid = N // 2 - 1
    rows, mode_rows = [], []
    for k in range(times_us.size):
        rows.append({
            "n_sites": N,
            "g_khz": float(task.g_khz),
            "max_bond_cap": int(task.max_bond),
            "t_us": float(times_us[k]),
            "sz_edge": float(sz[k, 0]),
            "sz_mid": float(sz[k, mid]),
            "sz_mean": float(np.mean(sz[k])),
            "n_loc_edge": float(n_local[k, 0]),
            "n_loc_mid": float(n_local[k, mid]),
            "n_loc_mean": float(np.mean(n_local[k])),
            "n_tot": float(np.sum(n_local[k])),
            "S_spin_bits": float(entropy[k]),
            "chi_mps": int(bond[k]),
            "energy": float(energy[k]),
            "purity_defect": float(purity[k]),
            **({f"n_col_{m}": float(n_collective[k, m]) for m in range(N)} if N <= 4 else {}),
        })
        if N == 16:
            mode_rows.append({"g_khz": float(task.g_khz), "max_bond_cap": int(task.max_bond), "t_us": float(times_us[k]), **{f"n_col_{m}": float(n_collective[k, m]) for m in range(16)}})
    return {
        "rows": rows, "col_rows": mode_rows, "max_dE": float(np.max(np.abs(energy - energy[0]))), "max_pur": float(np.max(purity)), "max_chi": int(np.max(bond)),
        "max_n_col": [float(v) for v in np.max(n_collective, axis=0)], "wall_s": time.perf_counter() - t0,
    }


def ramp(task: AdiabaticQuenchN2FockTask) -> dict[str, Any]:
    t0 = time.perf_counter()
    dt = float(task.t_total_ms) / int(task.n_steps)
    half, peak = 0.5 * float(task.t_total_ms), TWO_PI * float(task.g_peak_khz)

    def coupling(t_ms: float) -> float:
        elapsed = t_ms if t_ms <= half else float(task.t_total_ms) - t_ms
        return peak * (1.0 - np.exp(-elapsed / float(task.tau_ms))) / (1.0 - np.exp(-1.0))

    # Each step holds the coupling at the value in its middle.
    middle = np.array([coupling((k + 0.5) * dt) for k in range(int(task.n_steps))])
    result = rh.exact_rabi_hubbard_fock_ramp(
        rabi_hubbard_qpt_experiment(2, 0.0, trap_shift_khz=task.trap_shift_khz), jnp.asarray(middle), dt,
        mode_basis="collective", mode_cutoffs=tuple(int(c) for c in task.mode_cutoffs), krylov_dim=24,
    )
    sz_mean = np.asarray(result["sz_mean"])
    n_mode = np.asarray(result["n_col0"])
    tail = np.asarray(result["cutoff_tail"])
    rows = [{
        "n_sites": 2,
        "g_peak_khz": float(task.g_peak_khz),
        "trap_shift_khz": float(task.trap_shift_khz),
        "t_us": float(k * dt * 1e3),
        "g_khz": float(coupling(k * dt) / TWO_PI),
        "sz_mean": float(sz_mean[k]),
        "n_col0": float(n_mode[k]),
        "cutoff_tail": float(tail[k]),
    } for k in range(int(task.n_steps) + 1)]
    return {"rows": rows, "max_tail": float(np.max(tail)), "wall_s": time.perf_counter() - t0}


FOUR = {"n_sites": 4, "g_khz": 6.0}
MODES = {"mode_basis": "collective", "compute_entanglement": False}
SHORT = {"integrator": "midpoint", "mpo_cutoff": 1e-11}
LONG = {"n_sites": 16, "integrator": "strang", "mpo_cutoff": 1e-8, "tdvp_cutoff": 1e-9}
TABLES = {
    "exact2": ("exact_dynamics_n2.csv", exact, [ExactDynamicsTask(g_khz=2.0, mode_cutoffs=(8, 8)), ExactDynamicsTask(g_khz=7.0, mode_cutoffs=(12, 12))]),
    "exact4": ("exact_dynamics_n4.csv", exact, [ExactDynamicsTask(n_sites=4, g_khz=1.0, mode_cutoffs=(4, 8, 5, 4), **MODES), ExactDynamicsTask(**FOUR, mode_cutoffs=(5, 28, 7, 5), **MODES)]),
    "cutoffs": ("exact_dynamics_n4_cutoff_s8.csv", exact, [
        ExactDynamicsTask(n_sites=4, g_khz=1.0, mode_cutoffs=(7,) * 4),
        ExactDynamicsTask(**FOUR, t_max=0.5, n_steps=250, mode_cutoffs=(7,) * 4),
        ExactDynamicsTask(**FOUR, t_max=0.5, n_steps=250, mode_cutoffs=(9,) * 4),
        ExactDynamicsTask(**FOUR, t_max=0.5, n_steps=250, mode_cutoffs=(11,) * 4, compute_entanglement=False),
        ExactDynamicsTask(**FOUR, t_max=0.5, n_steps=250, mode_cutoffs=(5, 28, 7, 5), **MODES),
    ]),
    "larger": ("exact_dynamics_n4_larger_basis.csv", exact, [ShiftedDynamicsTask(**FOUR, mode_cutoffs=(6, 34, 9, 6), trap_shift_khz=s, **MODES) for s in (0.0, -0.3, 0.3, 0.7)]),
    "harmonic": ("hp_dynamics_n4_n16.csv", harmonic, [HolsteinPrimakoffTask(n_sites=n, g_khz=g) for n in (4, 16) for g in (1.0, 6.0)]),
    "variational2": ("td_ngsmps_n2.csv", variational, [TDNGSMPSDynamicsTask(n_sites=2, g_khz=g, max_bond=8, **SHORT) for g in (2.0, 7.0)]),
    "variational4": ("td_ngsmps_n4.csv", variational, [TDNGSMPSDynamicsTask(n_sites=4, g_khz=g, max_bond=16, **SHORT) for g in (1.0, 6.0)]),
    "variational16": ("td_ngsmps_n16.csv", variational, [TDNGSMPSDynamicsTask(g_khz=g, max_bond=m, **LONG) for g, m in ((1.0, 16), (6.0, 24))]),
    "ramp": ("adiabatic_quench_n2_fock.csv", ramp, [AdiabaticQuenchN2FockTask(trap_shift_khz=s) for s in (-0.3, 0.0, 0.3)]),
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("tables", nargs="*", metavar="table", help=", ".join(TABLES) + " (default: all)")
    parser.add_argument("--output", type=Path, default=DATA, help="folder of the tables")
    args = parser.parse_args()
    if unknown := set(args.tables) - set(TABLES):
        parser.error(f"unknown table: {', '.join(sorted(unknown))}")
    for name in args.tables or TABLES:
        file, compute, tasks = TABLES[name]
        results = [run(task, compute) for task in tasks]
        write(args.output, file, [row for r in results for row in r["rows"]])
        if name == "variational16":
            write(args.output, "td_ngsmps_n16_collective.csv", [row for r in results for row in r["col_rows"]])


if __name__ == "__main__":
    main()
