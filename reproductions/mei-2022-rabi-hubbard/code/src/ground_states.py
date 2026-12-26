"""Ground states of the calibrated chains of Fig. 2, and the mode frequencies of Fig. S2.

usage: ground_states.py [exact pairs stated sizes ramp modes] [--output data]

    exact   two and four ions, exact in a truncated Fock space and variational   exact_qpt_n2_n4.csv
    pairs   ten ions, five ion pairs, three trap frequencies                     qpt_exp_n10_pairs.csv
    stated  the same pairs at the measured couplings, lowest mode at 2 kHz,
            and with this mode shifted by 0.3 kHz                                variational_ten_ions.csv
    sizes   2 to 16 ions, central pair, three trap frequencies                   qpt_exp_sizes_bands.csv
    ramp    magnetization along the ramp of Fig. S7                              adiabatic_quench_s7.csv
    modes   mode frequencies of six ions                                         mode_calibration_s2.csv

The variational state is a matrix product state of the spins and Gaussian phonons that are displaced depending on the spins.
"""

import argparse
from pathlib import Path
import time
from typing import Any

import jax
import numpy as np

from chains import BETA_OVER_NU, DATA, MEASURED, RabiHubbardTask, rabi_hubbard_qpt_experiment, run, shift_to, write

from gaussianx.models import rabi_hubbard as rh
from gaussianx.tn import solve_spin_boson_ngsmps_ground, z2_projected_observables

TWO_PI = rh.TWO_PI
SHIFTS = (-0.3, 0.0, 0.3)  # of the trap frequency, in kHz
RATIOS = (0.2, 0.5, 0.75, 0.90, 0.98, 1.02, 1.05, 1.08, 1.12, 1.16, 1.22, 1.30, 1.40)


class ExactQPTCheckTask(RabiHubbardTask):
    """Exact and variational ground states of two or four ions."""

    n_sites: int = 2
    g_ratios: tuple[float, ...] = (0.4, 0.7, 0.9, 1.0, 1.1, 1.2, 1.4, 1.6, 2.0)
    max_bond: int = 16

    @property
    def slug(self) -> str:
        return f"exact-qpt-N{self.n_sites}-m{len(self.g_ratios)}"


class CalibratedQPTN10Task(RabiHubbardTask):
    """Ten ions at fixed couplings, for Figs. 2(a) to 2(e)."""

    g_khz_grid: tuple[float, ...] = (0.5, 1.5, 2.5, 3.2, 3.8, 4.1, 4.4, 4.6, 4.75, 4.9, 5.05, 5.2, 5.4, 5.6, 5.8, 6.0)
    trap_shift_khz: float = 0.0
    max_bond: int = 24

    @property
    def slug(self) -> str:
        return f"qpt-exp-N10-shift{self.trap_shift_khz:+.2f}-chi{self.max_bond}"


class CalibratedQPTSizeTask(RabiHubbardTask):
    """One chain of Figs. 2(f) and S6."""

    n_sites: int = 10
    g_ratios: tuple[float, ...] = RATIOS
    trap_shift_khz: float = 0.0
    max_bond: int = 24

    @property
    def slug(self) -> str:
        return f"qpt-exp-size-N{self.n_sites}-shift{self.trap_shift_khz:+.2f}-chi{self.max_bond}-m{len(self.g_ratios)}"


class AdiabaticQuenchGSTask(RabiHubbardTask):
    """Ground states along the first half of the ramp of Fig. S7."""

    n_sites: int = 2
    g_peak_khz: float = 5.4
    trap_shift_khz: float = 0.0
    n_grid: int = 14
    max_bond: int = 24

    @property
    def slug(self) -> str:
        return f"adiabatic-gs-N{self.n_sites}-gp{self.g_peak_khz:.2f}-shift{self.trap_shift_khz:+.2f}-m{self.n_grid}"


def variational(system, max_bond: int):
    """Observables of the variational state after the projection onto even parity, with the mean parity before it."""
    state = solve_spin_boson_ngsmps_ground(system, max_bond=max_bond, z2_symmetric=False, multi_start=True, tol=1e-7).checked().value
    return state, *z2_projected_observables(state, system)


def exact_check(task: ExactQPTCheckTask) -> dict[str, Any]:
    t0 = time.perf_counter()
    N = task.n_sites
    base = rabi_hubbard_qpt_experiment(2, 0.0) if N == 2 else rh.rabi_hubbard_uniform_chain(N, 0.0)
    gc = base.g_c_mf
    left, right = N // 2 - 1, N // 2
    rows = []
    for ratio in task.g_ratios:
        system = base.with_g(ratio * gc)
        exact = rh.exact_rabi_hubbard_fock_ground(system, mode_basis="collective", mode_cutoffs=(56, 8) if N == 2 else (24, 4, 4, 4))
        state, even, overlap = variational(system, task.max_bond)
        rows.append({
            "n_sites": N,
            "g_over_gc": float(ratio),
            "g_khz": float(ratio * gc / TWO_PI),
            "E_fock": float(exact.energy),
            "E_ngsmps_sb": float(state.energy),
            "E_ngsmps_even": float(even.energy),
            "rel_err_E": float(abs(even.energy - exact.energy) / abs(exact.energy)),
            # <sx sx> without the product of the means, which vanish in a state of even parity
            "C_center_fock": float(abs(exact.corr_xx[left, right] + exact.sigma_x[left] * exact.sigma_x[right])),
            "C_center_ngsmps": float(abs(even.corr_xx[left, right])),
            "sz_mean_fock": float(np.mean(np.asarray(exact.sigma_z))),
            "sz_mean_ngsmps": float(np.mean(np.asarray(even.sigma_z))),
            "n_col0_fock": float(exact.n_collective[0]),
            "n_col0_ngsmps": float(even.n_collective[0]),
            "fock_tail": float(exact.cutoff_tail),
            "parity_overlap": float(overlap),
        })
    return {"rows": rows, "wall_s": time.perf_counter() - t0}


def ten_ions(task: CalibratedQPTN10Task) -> dict[str, Any]:
    t0 = time.perf_counter()
    base = rabi_hubbard_qpt_experiment(10, 0.0, trap_shift_khz=task.trap_shift_khz)
    gc = base.g_c_mf
    pairs = ((4, 5), (3, 5), (3, 6), (2, 6), (2, 7))  # counted from zero
    rows = []
    for g_khz in task.g_khz_grid:
        _, even, overlap = variational(base.with_g(TWO_PI * g_khz), task.max_bond)
        rows.append({
            "trap_shift_khz": float(task.trap_shift_khz),
            "g_khz": float(g_khz),
            "g_over_gc": float((TWO_PI * g_khz) / gc),
            "gc_mf_khz": float(gc / TWO_PI),
            "energy": float(even.energy),
            "sz_mean": float(np.mean(np.asarray(even.sigma_z))),
            "parity_overlap": float(overlap),
            **{f"C_d{d}": float(abs(even.corr_xx[i, j])) for d, (i, j) in enumerate(pairs, start=1)},
        })
    return {"rows": rows, "wall_s": time.perf_counter() - t0}


def chain_length(task: CalibratedQPTSizeTask) -> dict[str, Any]:
    t0 = time.perf_counter()
    N = task.n_sites
    gc = rabi_hubbard_qpt_experiment(N, 0.0, trap_shift_khz=0.0).g_c_mf
    base = rabi_hubbard_qpt_experiment(N, 0.0, trap_shift_khz=task.trap_shift_khz)
    left, right = N // 2 - 1, N // 2
    rows = []
    for ratio in task.g_ratios:
        # The coupling in kHz stays the same when the trap frequency is shifted.
        _, even, overlap = variational(base.with_g(ratio * gc), task.max_bond)
        c = float(abs(even.corr_xx[left, right]))
        rows.append({
            "n_sites": N,
            "trap_shift_khz": float(task.trap_shift_khz),
            "g_over_gc": float(ratio),
            "g_khz": float(ratio * gc / TWO_PI),
            "gc_mf_khz": float(gc / TWO_PI),
            "energy": float(even.energy),
            "sz_mean": float(np.mean(np.asarray(even.sigma_z))),
            "C_center": c,
            "C_center_scaled": c * float(N) ** (2.0 * BETA_OVER_NU),
            "n_col0": float(even.n_collective[0]),
            "parity_overlap": float(overlap),
        })
    return {"rows": rows, "wall_s": time.perf_counter() - t0}


def along_ramp(task: AdiabaticQuenchGSTask) -> dict[str, Any]:
    t0 = time.perf_counter()
    N = task.n_sites
    base = rabi_hubbard_qpt_experiment(N, 0.0, trap_shift_khz=task.trap_shift_khz)
    t_fwd_ms = np.linspace(0.0, 1.0, int(task.n_grid))
    g_khz_grid = task.g_peak_khz * (1.0 - np.exp(-t_fwd_ms)) / (1.0 - np.exp(-1.0))
    rows = []
    for t_ms, g_khz in zip(t_fwd_ms, g_khz_grid, strict=True):
        if g_khz < 1e-9:
            sz_mean, n0, energy = -1.0, 0.0, float(-0.5 * np.sum(np.asarray(base.omega_0)))
        else:
            _, even, _ = variational(base.with_g(TWO_PI * float(g_khz)), task.max_bond)
            sz_mean, n0, energy = float(np.mean(np.asarray(even.sigma_z))), float(even.n_collective[0]), float(even.energy)
        rows.append({
            "n_sites": N,
            "g_peak_khz": float(task.g_peak_khz),
            "trap_shift_khz": float(task.trap_shift_khz),
            "t_fwd_us": float(t_ms * 1e3),
            "g_khz": float(g_khz),
            "gc_mf_khz": float(base.g_c_mf_khz),
            "sz_mean": sz_mean,
            "n_col0": n0,
            "energy": energy,
        })
    return {"rows": rows, "wall_s": time.perf_counter() - t0}


def mode_frequencies() -> list[dict[str, Any]]:
    """Modes of the six ions in Fig. S2, to first and second order in the coupling between the ions, and of the six ions in Fig. 2."""
    spacings, trap = (5.910, 5.142, 4.983, 5.142, 5.910), 2.47244  # um, and MHz, the highest mode read from Fig. S2(c)
    _, matrix, second = rh.calibrated_ion_chain_phonon_matrix(spacings, trap, 0.0, 0.0, second_order_rwa=True)
    _, _, first = rh.calibrated_ion_chain_phonon_matrix(spacings, trap, 0.0, 0.0, second_order_rwa=False)
    _, modes = np.linalg.eigh(np.asarray(matrix))
    chain = rabi_hubbard_qpt_experiment(6, 0.0)
    return [{
        "mode_idx": k,
        "s2_freq_2nd_mhz": float(second[k]),
        "s2_freq_1st_mhz": float(first[k]),
        "s2_rwa_shift_khz": float((second[k] - first[k]) * 1e3),
        "s2_com_weight": float((np.sum(modes[:, k]) ** 2) / 6.0),
        "qpt_n6_lab_mhz": float(chain.lab_modes_mhz[k]),
        "qpt_n6_meas_mhz": float(chain.measured_modes_mhz[k]),
        "qpt_n6_resid_khz": float((chain.lab_modes_mhz[k] - chain.measured_modes_mhz[k]) * 1e3),
    } for k in range(6)]


TABLES = {
    "exact": ("exact_qpt_n2_n4.csv", exact_check, [ExactQPTCheckTask(), ExactQPTCheckTask(n_sites=4, g_ratios=(0.5, 0.8, 1.0, 1.04, 1.2, 1.4))]),
    "pairs": ("qpt_exp_n10_pairs.csv", ten_ions, [CalibratedQPTN10Task(trap_shift_khz=s) for s in SHIFTS]),
    "sizes": ("qpt_exp_sizes_bands.csv", chain_length,
              [CalibratedQPTSizeTask(n_sites=n, g_ratios=(*RATIOS, 1.50) if n == 2 else RATIOS, trap_shift_khz=s) for n in (2, 6, 10, 14, 16) for s in SHIFTS]),
    "ramp": ("adiabatic_quench_s7.csv", along_ramp,
             [AdiabaticQuenchGSTask(n_sites=n, g_peak_khz=g, trap_shift_khz=s) for n, g in ((2, 5.40), (6, 5.20), (10, 5.18), (16, 5.06)) for s in SHIFTS]),
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("tables", nargs="*", metavar="table", help="exact, pairs, stated, sizes, ramp or modes (default: all)")
    parser.add_argument("--output", type=Path, default=DATA, help="folder of the tables")
    args = parser.parse_args()
    names = args.tables or [*TABLES, "stated", "modes"]
    if unknown := set(names) - {*TABLES, "stated", "modes"}:
        parser.error(f"unknown table: {', '.join(sorted(unknown))}")
    for name in names:
        if name == "modes":
            with jax.enable_x64():
                write(args.output, "mode_calibration_s2.csv", mode_frequencies())
            continue
        if name == "stated":
            with jax.enable_x64():
                tasks = [CalibratedQPTN10Task(g_khz_grid=(*MEASURED, 6.0), trap_shift_khz=shift_to(10, mode)) for mode in (1.7, 2.0, 2.3)]
            write(args.output, "variational_ten_ions.csv", [row for task in tasks for row in run(task, ten_ions)["rows"]])
            continue
        file, compute, tasks = TABLES[name]
        write(args.output, file, [row for task in tasks for row in run(task, compute)["rows"]])


if __name__ == "__main__":
    main()
