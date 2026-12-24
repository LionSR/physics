# Data

Couplings and frequencies in kHz are divided by $2\pi$. Times in columns with `_us` are in µs. Energies are in rad/ms. The unit of `g_over_gc` is the critical coupling of mean-field theory. Figure names are those of arXiv:2110.03227v3.

| Table | Content | Made by |
|---|---|---|
| `measured.csv` | measured points and error bars of Figs. 2 and 3, and of Fig. S6(d) for 14 ions | `read_figures.py` |
| `measured_ramp.csv` | measured magnetization of Fig. S7 | `read_figures.py` |
| `mode_spectrum.csv` | measured spectrum of Fig. S2(a) and the six frequencies calculated by the authors | `read_figures.py` |
| `published_ground_states.csv` | calculated curves of Figs. 2, S5(a) and S5(d) | `read_figures.py` |
| `published_dynamics.csv` | calculated curves of Figs. 3 and S8 | `read_figures.py` |
| `dmrg_ten_ions.csv` | DMRG for ten ions with the lowest vibration at 2 kHz, for several limits on the phonons | `phonon_cutoff.py line` |
| `variational_ten_ions.csv` | variational ground states of ten ions with the lowest vibration at 1.7, 2.0 and 2.3 kHz | `ground_states.py stated` |
| `qpt_exp_sizes_bands.csv` | variational ground states of 2, 6, 10, 14 and 16 ions, for three trap frequencies | `ground_states.py sizes` |
| `qpt_exp_n10_pairs.csv` | variational ground states of ten ions for five pairs, with the lowest vibration at 2.13 kHz | `ground_states.py pairs` |
| `exact_qpt_n2_n4.csv` | exact and variational ground states of two ions and of four ions in a uniform chain | `ground_states.py exact` |
| `adiabatic_quench_s7.csv` | variational ground states at the couplings of the ramp in Fig. S7, for two ions up to 5.40 kHz, where the ticks of the figure give 5.50 kHz | `ground_states.py ramp` |
| `mode_calibration_s2.csv` | calculated vibrations of six ions | `ground_states.py modes` |
| `phonon_cutoff.csv` | DMRG for ten ions at 6 kHz and for 30 ions in a uniform chain, for several limits on the phonons | `phonon_cutoff.py cutoffs` |
| `qpt_uniform_scaling.csv` | two variational solutions for uniform chains of 2 to 30 ions | `uniform_chains.py` |
| `qpt_uniform_bond_check.csv` | 30 ions with larger bond dimensions and another random start | `uniform_chains.py` |
| `qpt_uniform_crossings.csv`, `qpt_uniform_summary.json` | crossings and checks of the uniform chains | `uniform_crossings.py` |
| `exact_dynamics_n2.csv` | exact evolution of two ions at 2 and 7 kHz | `dynamics.py exact2` |
| `exact_dynamics_n4.csv` | exact evolution of four ions at 1 and 6 kHz in a basis of collective vibrations | `dynamics.py exact4` |
| `exact_dynamics_n4_larger_basis.csv` | the same at 6 kHz in a larger basis, for four trap frequencies | `dynamics.py larger` |
| `exact_dynamics_n4_cutoff_s8.csv` | four ions with at most 6, 8 and 10 phonons per ion | `dynamics.py cutoffs` |
| `td_ngsmps_n2.csv`, `td_ngsmps_n4.csv`, `td_ngsmps_n16.csv` | evolution of the variational state for 2, 4 and 16 ions | `dynamics.py variational2 variational4 variational16` |
| `td_ngsmps_n16_collective.csv` | phonons in the 16 collective vibrations for the same runs. No figure or check uses it. | `dynamics.py variational16` |
| `hp_dynamics_n4_n16.csv` | harmonic approximation for 4 and 16 ions | `dynamics.py harmonic` |
| `adiabatic_quench_n2_fock.csv` | exact evolution of two ions along a ramp to 5.40 kHz whose way down mirrors the way up. Only the way up is used, as a check. | `dynamics.py ramp` |
| `two_ions.csv` | exact ground state of two ions | `two_ions.py` |
| `two_ions_published.csv` | vertices of the published curve of two ions, and the ground state with its parameters | `two_ions.py` |
| `two_ions_evolution.csv` | exact evolution of two ions along the ramp, with and without loss of coherence, and after the sudden start | `two_ions.py` |
| `comparison.csv` | one row for every measured point of Figs. 2 and 3 and every calculation | `compare.py` |

`two_ions.py`, `compare.py` and `uniform_crossings.py` are in `code/figure-reproduction/`, and the other programs are in `code/src/`.

## Columns that need explanation

**Measured and published values**

- `ions` names one ion or a pair, counted from one end of the chain. `C` is the correlation $C_{ij}$, and `C_scaled` the correlation times $N^{1/4}$ for $N$ ions. `sz` is the magnetization $\langle\sigma_z\rangle$ of one ion. `error` is half the length of the error bar, one standard error.
- `g_khz` is empty where the figure has an axis in units of the critical coupling, and `g_over_gc` is empty otherwise.
- `step` in `measured_ramp.csv` counts the points along the ramp from 0 to 20. The axis of Fig. S7 runs on beyond the turning point. `position_khz` is the position on this axis and `g_khz` the coupling that follows, which is twice the coupling at the turning point minus the position on the way down.
- `pair` in `published_ground_states.csv` is the distance of the two ions for Figs. 2(a) to 2(e), `center` for the two central ions and `half` for two ions at half the length of the chain. `curve` is `nominal` for the line, and `low` and `high` for the two sides of its shaded range.
- `cutoff` in `published_dynamics.csv` is the largest number of phonons per ion in Fig. S8. The paper does not state it for Fig. 3. The curves have one row for every 2 µs.

**Calculated ground states**

- `cutoff` is the largest number of phonons per ion, `max_bond` the bond dimension, and `seed` the random start. `pair` is the distance of the two ions, or `center` and `half` as above. `max_phonons` is the mean number of phonons on the ion with the most, and `top_level_weight` the largest probability of the highest allowed number.
- `C_d1` to `C_d5` are the correlations of the pairs 5–6, 4–6, 4–7, 3–7 and 3–8 of ten ions. `C_center` and `C_half` belong to the central pair and to pairs at half the length of the chain.
- `trap_shift_khz` is the shift of the trap frequency. In `variational_ten_ions.csv` the three values −0.427, −0.127 and 0.173 put the lowest vibration at 1.7, 2.0 and 2.3 kHz. In the other tables 0 is the highest measured frequency, and `g_over_gc` in `qpt_exp_sizes_bands.csv` refers to the $g_c$ without a shift.
- `gc_mf_khz` is the critical coupling of mean-field theory, $\sqrt{\omega_0\delta_0}/2$.
- `parity_overlap` is the mean parity of the variational state before it is projected onto even parity. It is 1 below the transition and falls to 0 above it.
- `branch` is `z2_sym` for the solution in which the mean of $\sigma^x$ vanishes from the start, and `proj` for the one that is projected onto even parity afterwards.
- The endings `_fock` and `_ngsmps` mark the exact and the variational values, `E_ngsmps_sb` the energy before the projection. `n_col0` is the number of phonons in the lowest vibration.
- `C_minus` and `C_plus` in `two_ions.csv` are the correlations for a trap frequency that is lower and higher by 0.3 kHz.
- `two_ions_published.csv` has one row for every vertex of the published curve. `g_over_gc` is its position in Fig. 2(f), `g_khz` the same in steps of 0.2 kHz, and `C_published` its correlation. `C` is our correlation at `g_khz`, and `C_next` at the next step, both with the lowest vibration at 2 kHz and at most ten phonons per ion. `C_next` agrees with `C_published`, see `supplementary/figures.md`.
- `s2_freq_2nd_mhz` and `s2_freq_1st_mhz` in `mode_calibration_s2.csv` are the frequencies with and without the correction for pairs of phonons. The columns with `qpt_n6` belong to the six ions of Fig. 2.

**Calculated evolution**

- `sz_edge` and `n_loc_edge` are the magnetization and the number of phonons of the first ion. `sz_mid` and `n_loc_mid` belong to the second of four ions and the eighth of 16. For two ions both are the first ion. `n_col_0` and so on are the numbers of phonons in the collective vibrations, from the lowest frequency on.
- `S_bits` is the entanglement entropy between the two halves of the chain, with spins and phonons. `S_spin_bits` is the entropy of the matrix product state of the spins alone, and `chi_mps` its bond dimension.
- `mode_basis` is `local` for a limit on the phonons of each ion and `collective` for one on each collective vibration. `cutoffs` lists the numbers of levels, which are larger by one than the largest numbers of phonons. `n_cut` is that largest number for `local` and −1 for `collective`. `cutoff_tail` is the largest probability of the highest level of a vibration.
- `max_real_eig` is the largest growth rate of the harmonic approximation in 1/ms, and `unstable` is 1 if it is positive.
- `run` in `two_ions_evolution.csv` is `ramp`, `ramp with dephasing` for the loss of coherence with the time in `coherence_ms`, or `switched on` for the sudden start.

**Comparison**

- `theory` is `exact`, `ramp` (exact evolution of two ions while the coupling rises), `dmrg`, `variational`, `harmonic` or `published`. `residual` is the prediction minus the measured value.
- `numerical_error` is estimated for every point. For ten ions it is the difference from DMRG with at most 24 phonons, and at least 0.5% for DMRG itself. For the longer and shorter chains it is the relative error found for ten ions at the same ratio to $g_c$. For two ions it is the difference from the exact value, which for the published curve comes mainly from its displacement. It is zero for the exact value itself and for the ramp. For the evolution it is the difference from the exact one, and for the exact one the change with a smaller basis. For 16 ions it is the difference from the harmonic approximation at 1 kHz, and it is unknown at 6 kHz.
- `low` and `high` are the smallest and the largest prediction if the trap frequency shifts by up to 0.3 kHz. They are empty where this was not calculated.
- `finding` is `within` or `outside` the error bar, or `inconclusive` with the `reason`. The reasons are a numerical error above the error bar (`not converged`), an unknown one (`convergence unknown`), and the two axes for 14 ions.

## Origin of the measured and published values

The paper has no tables of its data. Its figures are vector graphics, except Figs. S9 and S10. `read_figures.py` reads the coordinates of the markers, error bars and lines from the [source of version 3](https://arxiv.org/e-print/2110.03227v3) and converts them with the ticks of the axes. It checks the SHA-256 sum of every figure. The downloaded file has 7,036,284 bytes and the SHA-256 sum `8efb2cc4217ce6fcae604ebf0fc3704831aaaced0d26359e6b0d2a3b0fb2fce2`. The error of the reading is below 0.0001 in correlations and magnetizations. The values are given with four decimals.

The authors distribute version 3 on arXiv under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). This folder contains the values, but no figure of the paper. Our figures redraw the values in our own layout.
