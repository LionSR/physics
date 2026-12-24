# Figure, table and claim checks

Run from the folder of this reproduction after the setup in `environment/README.md`. Outputs go to `code/figure-reproduction/generated/`, which is not committed. The commands take a few seconds each, and `two_ions.py` about a minute. None of them needs gaussianx.

## Figures and tables

| Item | File | Command | Input | Output | Status | Notes |
|---|---|---|---|---|---|---|
| Fig. 1 | `paper/fig1.png` | `.venv/bin/python code/figure-reproduction/fig01_ten_ions.py` | `data/measured.csv`, `published_ground_states.csv`, `dmrg_ten_ions.csv`, `variational_ten_ions.csv` | `generated/fig1.png` | reproduced | byte-identical with the pinned packages |
| Fig. 2 | `paper/fig2.png` | `.venv/bin/python code/figure-reproduction/fig02_chain_lengths.py` | `data/measured.csv`, `published_ground_states.csv`, `two_ions.csv`, `two_ions_evolution.csv`, `qpt_exp_sizes_bands.csv`, `dmrg_ten_ions.csv` | `generated/fig2.png` | reproduced | byte-identical with the pinned packages |
| Fig. 3 | `paper/fig3.png` | `.venv/bin/python code/figure-reproduction/fig03_dynamics.py` | `data/measured.csv`, `published_dynamics.csv`, `two_ions_evolution.csv`, `exact_dynamics_n2.csv`, `exact_dynamics_n4.csv`, `exact_dynamics_n4_larger_basis.csv`, `td_ngsmps_n2.csv`, `td_ngsmps_n4.csv`, `td_ngsmps_n16.csv`, `hp_dynamics_n4_n16.csv` | `generated/fig3.png` | reproduced | byte-identical with the pinned packages |
| Fig. 4 | `paper/fig4.png` | `.venv/bin/python code/figure-reproduction/fig04_phonons.py` | `data/dmrg_ten_ions.csv`, `variational_ten_ions.csv`, `phonon_cutoff.csv`, `qpt_uniform_scaling.csv`, `published_ground_states.csv`, `published_dynamics.csv`, `exact_dynamics_n4_cutoff_s8.csv`, `exact_dynamics_n4_larger_basis.csv` | `generated/fig4.png` | reproduced | byte-identical with the pinned packages |
| Tables 1 and 2 | in `paper/report.md` | `.venv/bin/python code/figure-reproduction/table01_deviations.py` | `data/comparison.csv` | `generated/table01_deviations.md` | reproduced | the file also has the table of all couplings in `supplementary/checks.md` |
| Comparison | `data/comparison.csv` | `.venv/bin/python code/figure-reproduction/compare.py` | the tables of Figs. 1 to 3 | `generated/comparison.csv` | reproduced | byte-identical |
| Two ions | `data/two_ions.csv`, `two_ions_published.csv`, `two_ions_evolution.csv` | `.venv/bin/python code/figure-reproduction/two_ions.py` | `data/measured.csv`, `measured_ramp.csv`, `published_ground_states.csv`, `exact_qpt_n2_n4.csv`, `exact_dynamics_n2.csv`, `adiabatic_quench_n2_fock.csv` | the same names in `generated/` | reproduced | a calculation from scratch, which also prints the checks of two ions. The last digits may depend on the computer. |
| Crossings | `data/qpt_uniform_crossings.csv`, `qpt_uniform_summary.json` | `.venv/bin/python code/figure-reproduction/uniform_crossings.py` | `data/qpt_uniform_scaling.csv`, `qpt_uniform_bond_check.csv` | the same names in `generated/` | reproduced | byte-identical |
| Fig. S2 | `supplementary/figS2.png` | `.venv/bin/python code/figure-reproduction/figS02_modes.py` | `data/mode_spectrum.csv`, `mode_calibration_s2.csv` | `generated/figS2.png` | reproduced | byte-identical with the pinned packages |
| Fig. S5 | `supplementary/figS5.png` | `.venv/bin/python code/figure-reproduction/figS05_uniform_chains.py` | `data/qpt_uniform_scaling.csv`, `published_ground_states.csv` | `generated/figS5.png` | reproduced | byte-identical with the pinned packages |
| Fig. S6 | `supplementary/figS6.png` | `.venv/bin/python code/figure-reproduction/figS06_all_lengths.py` | `data/measured.csv`, `published_ground_states.csv`, `qpt_exp_sizes_bands.csv` | `generated/figS6.png` | reproduced | byte-identical with the pinned packages |
| Fig. S7 | `supplementary/figS7.png` | `.venv/bin/python code/figure-reproduction/figS07_ramp.py` | `data/measured_ramp.csv`, `two_ions_evolution.csv`, `adiabatic_quench_s7.csv` | `generated/figS7.png` | reproduced | byte-identical with the pinned packages |
| Fig. S8 | `supplementary/figS8.png` | `.venv/bin/python code/figure-reproduction/figS08_phonon_limit.py` | `data/measured.csv`, `published_dynamics.csv`, `exact_dynamics_n4_cutoff_s8.csv`, `exact_dynamics_n4_larger_basis.csv` | `generated/figS8.png` | reproduced | byte-identical with the pinned packages |
| Fig. S9 | `supplementary/figS9.png` | `.venv/bin/python code/figure-reproduction/figS09_collective_modes.py` | `data/exact_dynamics_n4_larger_basis.csv`, `td_ngsmps_n4.csv` | `generated/figS9.png` | reproduced | byte-identical with the pinned packages. The four published values were read by eye and are in the script. |
| Fig. S10 | `supplementary/figS10.png` | `.venv/bin/python code/figure-reproduction/figS10_harmonic.py` | `data/exact_dynamics_n4.csv`, `hp_dynamics_n4_n16.csv` | `generated/figS10.png` | reproduced | byte-identical with the pinned packages |

The numbers of our supplementary figures are those of the paper. Table 3 of the report states results in words, which `check_claims.py` tests.

## All numbers

`.venv/bin/python code/figure-reproduction/check_claims.py` recomputes the numbers of the report from `data/` and prints one line for each. It also tests the statements in words against limits. Expected last line: `all claims agree with the tables`.

`.venv/bin/python code/figure-reproduction/checks.py` prints the numbers of `supplementary/checks.md` and `supplementary/figures.md`. `two_ions.py` prints those of the calculation for two ions.

## Quick claim checks

| Claim | Where | Command | Expected | Evidence |
|---|---|---|---|---|
| The correlations of ten ions rise near the predicted coupling | Fig. 1 | `check_claims.py`, line "41 of the 45 points are compatible with both calculations" | 41 for DMRG and for the variational state | points read from the figures of the paper, against two calculations with a drift of the trap by up to 0.3 kHz for every point |
| They rise more slowly than calculated | Fig. 1 | `checks.py`, lines after "one shift of the trap frequency for all pairs at one coupling" | best shift from −0.20 kHz at 4.57 kHz to 0.10 kHz at 5.26 kHz, and 30 points within the error bars | the same, with one drift for all pairs at one coupling |
| At stronger coupling the central ions of longer chains are less correlated than calculated | Fig. 2 | `check_claims.py`, line "only 35 to 81%" | 0.352 to 0.815 of the calculated correlation above 1.1 g_c | the same, with DMRG for ten ions and the variational state for 6, 14 and 16 |
| For two ions the ramp is too fast to stay in the ground state, but the data are closer to the ground state | Fig. 2a | `checks.py`, lines "2 ions, unscaled correlation" and "2 ions, measured" | at 1.22 g_c 0.485 in the ground state, 0.215 along the ramp and 0.508(35) measured | exact calculation from scratch against points of the paper |
| The published calculation for ten ions allows at most ten phonons per ion | Fig. 4a | `check_claims.py`, line "agrees with the published curves of all five pairs" | largest difference 0.0117 | DMRG with several limits. The paper states the limit for uniform chains only. |
| The published curve of two ions is drawn 0.2 kHz too far to the left | Fig. 2a | `two_ions.py`, lines after "published line of two ions" | largest difference 0.1437 as drawn and 0.0025 one step further on | exact ground state with the stated parameters and at most ten phonons per ion |
| The published calculation for ten ions is closer to the data for the nearest pairs only because of its limit on the phonons | Table 1 | `check_claims.py`, line "larger, by 30% at 6 kHz" | 30.22 | the same |
| At strong coupling two ions follow the exact evolution with a smaller amplitude | Fig. 3a, Table 2 | `check_claims.py`, line "smaller by about 16%" | 0.1605, a fitted factor | exact evolution against points of the paper |
| After 0.13 ms the evolution of four ions does not test the model | Fig. 3b and c | `checks.py`, lines "first time at which the drift changes the prediction" | 140 and 130 µs, at 21 and 24 of 41 points | exact evolution with three trap frequencies |
| For 16 ions the accuracy of the variational state is unknown | Fig. 3d and e | `checks.py`, line "16 ions at 6 kHz: relative drift of the energy" | 0.032, and 4.33 of at most 4.58 bits | one run with a single bond dimension |

No blockers: all rows run from the shipped tables. The programs behind the tables are described in `code/src/README.md`.
