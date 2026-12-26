# Checks and limits with their numbers

`code/figure-reproduction/checks.py` prints the numbers of this file, unless another program is named. Couplings and frequencies in kHz are divided by $2\pi$. The unit $g_c$ is the critical coupling of mean-field theory. The theories have the names of the report. Supplementary figures of the paper are in [figures.md](figures.md).

## The measured values

- **Reading of the figures.** `code/src/read_figures.py` converts the coordinates of the drawings with the ticks of the axes. The major ticks lie within 0.002 points of their expected positions on the page, which corresponds to less than 0.0001 in every correlation and magnetization. The central ions of the chain of ten ions appear in Fig. 2(a) and, multiplied by $10^{1/4}$, in Fig. 2(f). The two readings agree within 0.0001.
- **Error bars of Fig. 3.** In all ten curves the error bars equal $\sqrt{(1-z^2)/M}$ within 0.0002, where $z$ is the magnetization and $M$ is 200 or 400. They are therefore the statistical error of $M$ repetitions and contain no systematic error.
- **Measured quantity.** The paper turns the measured direction of both spins from $x$ to $y$ and takes the amplitude of the resulting oscillation as the correlation $C_{ij}$. This equals $|\langle\sigma_i^x\sigma_j^x\rangle|$ only without correlations along $y$, which the paper assumes. For two ions the exact calculation confirms it. The two quantities differ by at most 0.0025 in the ground state and 0.0032 along the ramp (`code/figure-reproduction/two_ions.py`).
- **Offset at weak coupling.** The correlation cannot be negative, so noise makes it too large. The two points of the most distant pair of ten ions below 4 kHz are 0.034 and 0.018, where the calculated value is below 0.001.
- **Detection.** For neighbours the paper states a correlated error of 5% and a fidelity of 97 to 98% for each ion. By its own formula, the measured correlation is then 0.84 to 0.87 of the true one. The correlated error is smaller for distant pairs. The published values are not corrected, and neither are ours. Drift and detection together lower the calculated correlation of the central ions to the measured one, except at four points above $1.1\thinspace g_c$ with six to 16 ions. The three points of six ions above $1.3\thinspace g_c$ lie lower by 2.6, 5.2 and 2.7 error bars, and the point of ten ions at the largest coupling by 1.4. For this estimate we take the most favourable drift within 0.3 kHz at every point and the larger loss by detection.

## The vibrations

We solve the equations of motion of the ions for all chains, without the library. The input is the distances between the ions and the highest measured frequency, both from the paper.

- **Sudden start.** The supplement of the paper lists the frequencies of all vibrations relative to the lasers. Ours agree with them within 0.07, 0.10 and 0.14 kHz for two, four and 16 ions.
- **Slow increase of the coupling.** The lowest vibration has 2.07, 2.15, 2.11, 2.10 and 2.09 kHz for 2, 6, 10, 14 and 16 ions. In our tables it has 2.07, 2.17, 2.13, 2.13 and 2.11 kHz, because the programs treat the coupling between the ions to second order, as the paper does. The measured spectra give 2.05, 2.015, 1.95, 1.98 and 2.06 kHz, close to the 2 kHz in the paper. The fitted distances thus reproduce the lowest measured frequency within 0.18 kHz, which is less than the drift of the trap.

## Ten ions · Figs. 1 and 2(a) to 2(e) of the paper

**Drift of the trap.** The critical coupling is 4.25, 4.61 and 4.94 kHz if the lowest vibration has 1.7, 2.0 and 2.3 kHz. At a coupling of 5.14 kHz the variational correlation of neighbours is then 0.58, 0.35 and 0.07, and the measured value is 0.22. If every point may have its own drift within this range, 41 of the 45 points are compatible with DMRG and with the variational state. Of the other four, the pairs 5–6 and 4–6 at 5.60 kHz lie below the range, and the pairs 5–6 and 3–8 at 2.54 kHz lie above it by about 0.03. With the published curves and their own range, 37 points are compatible.

The camera records all ions at once, so the five pairs at one coupling share the drift. The table gives the largest number of pairs that one shift of the trap frequency brings within the error bars, and the shift with the smallest sum of squared deviations, measured in error bars. We interpolate the variational correlations between the three calculated trap frequencies. The audit repeated this with DMRG at 21 trap frequencies, and the best shifts changed by up to 0.07 kHz.

| Coupling (kHz) | 2.54 | 3.88 | 4.57 | 4.87 | 5.01 | 5.14 | 5.26 | 5.38 | 5.60 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Pairs within the error bar, of 5 | 3 | 5 | 4 | 4 | 3 | 3 | 4 | 2 | 2 |
| Best shift (kHz) | −0.30 | −0.30 | −0.20 | −0.17 | 0.02 | 0.05 | 0.10 | 0.04 | 0.28 |
| Sum of squares | 4.9 | 1.7 | 8.0 | 2.5 | 4.7 | 6.2 | 3.3 | 28.5 | 73.7 |

These are 30 points. Between 4.57 and 5.26 kHz the best shift grows from −0.20 to 0.10 kHz. The measured correlations thus rise more slowly with the coupling than the calculated ones. At 5.38 and 5.60 kHz no shift fits. If one shift described all pairs, the sum should be about 4.

**Below and above the transition.** DMRG has a mean absolute deviation of 0.028 for the 15 points below 4.7 kHz, which is close to the error bar of 0.026. For the 30 points above, it is 0.072 at an error bar of 0.029.

**Decay with the distance.** The table gives the measured correlation divided by that of DMRG for the five pairs, and the correlation of the most distant pair divided by that of the nearest one.

| Coupling (kHz) | 5–6 | 4–6 | 4–7 | 3–7 | 3–8 | Far over near, measured | DMRG | Published |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5.38 | 0.65 | 0.79 | 1.16 | 1.66 | 2.65 | 0.39(13) | 0.097 | 0.085 |
| 5.60 | 0.51 | 0.54 | 0.76 | 1.18 | 1.66 | 0.38(7) | 0.116 | 0.093 |

The calculated ratio of the far to the near pair grows with the coupling. At 6 kHz, the end of the range, it is 0.155 with DMRG, and 0.215, 0.156 and 0.115 with the variational state if the lowest vibration has 1.7, 2.0 and 2.3 kHz. An offset of 0.03 in both pairs, as at weak coupling, would reduce the measured ratios only to 0.33 and 0.31.

The correlation is the amplitude of a fitted oscillation, which is never negative. If the two components of this oscillation have the printed error, the amplitude of the most distant pair comes out too large by 0.017 and 0.003 on average at the two couplings. Its excess over DMRG is 0.078 and 0.045.

**Limit on the phonons.** With at most ten phonons per ion our DMRG agrees with the published curves within 0.012 for all pairs and couplings. At 6 kHz the largest difference is 0.034, 0.001 and 0.031 for the limits 9, 10 and 11. This is how we infer the limit, which the paper states only for the uniform chains. The table gives the published correlation of neighbours divided by ours with 24 phonons.

| Coupling (kHz) | 2.54 | 3.88 | 4.57 | 4.87 | 5.01 | 5.14 | 5.26 | 5.38 | 5.60 | 6.00 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Published over DMRG, 24 phonons | 1.00 | 0.99 | 0.98 | 0.93 | 0.90 | 0.89 | 0.87 | 0.85 | 0.81 | 0.77 |
| Variational state over DMRG, 24 phonons | 1.00 | 1.00 | 0.97 | 0.76 | 1.08 | 1.02 | 1.00 | 1.00 | 1.00 | 1.00 |

At 6 kHz a limit of 30 phonons changes the correlations by at most 0.2%. At 5.0 kHz a bond dimension of 40 instead of 30 changes them by less than 0.1%, and another random start does not change them. The ion with the most phonons has 7.8 on average at 6 kHz.

**Variational state.** From 5.2 kHz on it agrees with DMRG within 0.4% for all pairs. Close to the transition it is less accurate, as the table shows.

**A longer chain.** The table shows the scaled correlation $N^{1/4}C$ for a uniform chain of 30 ions at $1.6\thinspace g_c$.

| Pair | Published | Limit 10 | 14 | 20 | 30 | 40 | Variational state |
|---|---:|---:|---:|---:|---:|---:|---:|
| Central ions | 1.482 | 1.482 | 1.711 | 1.892 | 2.021 | 2.040 | 2.040 |
| Half the chain apart | 1.445 | 1.445 | 1.661 | 1.816 | 1.899 | 1.907 | 1.907 |

The ion with the most phonons has 16.6 on average here. With the limit of ten, a bond dimension of 48 instead of 30 does not change the result.

## Two ions

**From scratch.** `code/figure-reproduction/two_ions.py` uses only NumPy and SciPy and shares no code with the programs in `code/src/`.

- The ground-state correlations of both programs agree within a relative $2\times10^{-4}$ if both use a lowest vibration of 2.0694 kHz. This value contains the coupling between the ions to second order, as in the paper. Without this approximation it is 2.0651 kHz, which changes the correlation by up to 1.2%. The report uses the second value for two ions.
- The evolution of the magnetization in Fig. 3(a) of the paper agrees within 0.0001 at 2 kHz and 0.0015 at 7 kHz. The main program allows 7 and 11 phonons per ion there, and this one 15.
- The magnetization along the ramp agrees within $2\times10^{-7}$ on the way up.
- The program for the loss of coherence follows a density matrix. Without this loss it agrees with the exact evolution within $10^{-5}$. More phonons change its magnetization by at most 0.003 and its correlation by 0.006.

**Published curves.** The published evolution agrees with ours within 0.0013 at 2 kHz and 0.027 at 7 kHz. Its limit on the phonons is therefore not a problem for two ions. The published ground state is displaced (see [figures.md](figures.md)).

**Timing.** We shift the exact curve at 7 kHz in time until it fits the measured one best, with a free amplitude and offset. The shift is −2, −1, 3 and 8.5 µs for the four intervals of 0.1 ms. The oscillation has a period of 0.14 ms.

**Coupling.** The mean absolute deviation of the evolution at 7 kHz is 0.122. With a coupling of 6.8 or 7.2 kHz it is 0.230 or 0.142. The oscillation thus tests the coupling to about 0.2 kHz.

## Four ions at 6 kHz

**Limit on the phonons.** The reference is a basis of the four collective vibrations with at most 5, 33, 8 and 5 quanta. The table gives the mean and, in parentheses, the largest absolute difference from it during 0.4 ms.

| Calculation | Magnetization, first ion | Magnetization, second ion | Phonons, second ion |
|---|---:|---:|---:|
| At most 6 phonons per ion | 0.029 (0.159) | 0.065 (0.243) | 0.319 (0.979) |
| At most 8 phonons per ion | 0.012 (0.042) | 0.048 (0.156) | 0.285 (0.740) |
| At most 10 phonons per ion | 0.008 (0.039) | 0.026 (0.121) | 0.218 (0.867) |
| Smaller basis, at most 4, 27, 6 and 4 quanta | 0.008 (0.030) | 0.006 (0.032) | 0.042 (0.152) |
| Variational state | 0.040 (0.248) | 0.075 (0.280) | 0.163 (0.614) |
| Published, Fig. 3 | 0.014 (0.056) | 0.053 (0.168) | 0.284 (0.747) |

In a separate test, a still larger basis with 43 quanta of the second vibration changed the magnetization by at most 0.007. This run is not part of the folder. With at most 6, 8 and 10 phonons per ion, the magnetization of the second ion differs from the reference by more than 0.05 from 0.132, 0.148 and 0.190 ms on. Its number of phonons does so already from 0.076, 0.094 and 0.096 ms on. The variational magnetization agrees with the reference within 0.047 and 0.072 for the first and the second ion up to 0.1 ms.

**Published calculation.** We compared the published curves with our calculations for the limits 6, 8 and 10. The mean differences are 0.034, 0.004 and 0.018 for the first spin, 0.036, 0.007 and 0.029 for the second one, and 0.110, 0.016 and 0.199 for the phonons of the second ion. The largest entanglement entropy between the two halves of the chain is 5.13 bits in the figure. In our calculation it is 5.55 and 5.13 bits with the limits 6 and 8. We infer a limit of eight. The paper estimates that a limit of six phonons per ion is needed for an average of 1.5 phonons. In the reference the second ion has 2.2 phonons at 0.3 ms, and 1.6 in the published curve.

**Drift of the trap.** The table gives the mean magnetization between 0.17 and 0.23 ms.

| Ion | Measured | Lower by 0.3 kHz | As stated | Higher by 0.3 kHz | Higher by 0.7 kHz |
|---|---:|---:|---:|---:|---:|
| First | −0.019 | 0.210 | 0.183 | 0.072 | −0.042 |
| Second | 0.100 | 0.009 | 0.279 | 0.039 | −0.021 |

The range of the drift exceeds the error bar for the first time at 0.14 ms for the first ion and at 0.13 ms for the second one, and at 21 and 24 of the 41 points in total. For two ions at 7 kHz this happens at 0.305 ms, and at 19 of 160 points.

## All couplings of Fig. 3

The table extends Table 2 of the report to weak coupling and to the harmonic approximation. It gives the mean absolute deviation and the number of points within the error bar.

| Ion | Coupling (kHz) | Points | Error bar | Exact | Published | Variational state | Harmonic |
|---|---:|---:|---:|---:|---:|---:|---:|
| 2 ions, first | 2 | 160 | 0.038 | 0.123 (1) | 0.124 (1) | 0.123 (1) | – |
| 2 ions, first | 7 | 160 | 0.067 | 0.122 (56) | 0.125 (51) | 0.142 (39) | – |
| 4 ions, first | 1 | 41 | 0.028 | 0.119 (0) | 0.120 (0) | 0.119 (0) | 0.115 (0) |
| 4 ions, first | 6 | 41 | 0.071 | 0.084 (24) | 0.091 (22) | 0.086 (22) | diverges (0) |
| 4 ions, second | 1 | 41 | 0.029 | 0.136 (0) | 0.136 (0) | 0.136 (0) | 0.128 (0) |
| 4 ions, second | 6 | 41 | 0.070 | 0.101 (15) | 0.083 (19) | 0.104 (17) | diverges (1) |
| 16 ions, first | 1 | 41 | 0.031 | – | – | 0.099 (0) | 0.099 (0) |
| 16 ions, first | 6 | 41 | 0.050 | – | – | 0.057 (21) | diverges (1) |
| 16 ions, eighth | 1 | 41 | 0.029 | – | – | 0.159 (0) | 0.157 (0) |
| 16 ions, eighth | 6 | 41 | 0.050 | – | – | 0.082 (13) | diverges (1) |

**Loss of contrast.** The next table multiplies the exact magnetization, or the variational one for 16 ions, by the factor that fits the data best. It also gives the deviation of a constant, namely the median of the measured values, for times from 0.05 ms on. A theory explains the shape of a curve only if it is closer than the constant.

| Ion | Coupling (kHz) | Best factor | Deviation with it | Deviation from 0.05 ms on, without factor | Constant |
|---|---:|---:|---:|---:|---:|
| 2 ions, first | 2 | 0.88 | 0.034 | 0.122 | 0.036 |
| 2 ions, first | 7 | 0.84 | 0.098 | 0.130 | 0.334 |
| 4 ions, first | 1 | 0.89 | 0.037 | 0.125 | 0.037 |
| 4 ions, first | 6 | 0.82 | 0.072 | 0.081 | 0.053 |
| 4 ions, second | 1 | 0.88 | 0.042 | 0.143 | 0.035 |
| 4 ions, second | 6 | 0.83 | 0.088 | 0.106 | 0.061 |
| 16 ions, first | 1 | 0.91 | 0.025 | 0.100 | 0.026 |
| 16 ions, first | 6 | 0.98 | 0.057 | 0.050 | 0.077 |
| 16 ions, eighth | 1 | 0.84 | 0.023 | 0.160 | 0.026 |
| 16 ions, eighth | 6 | 0.86 | 0.075 | 0.079 | 0.046 |

At weak coupling the factor accounts for most of the deviation, but it was fitted. The first measured value is 0.81 to 0.91 in all curves, although every spin should be up at that time. Beyond 0.05 ms, only two ions at 7 kHz and the first of 16 ions at 6 kHz show a structure that a theory explains better than a constant.

**Sixteen ions.** At 6 kHz the energy of the variational state changes by a relative 3.2%, and at 1 kHz by $10^{-4}$. The entropy between two parts of the chain of spins reaches 4.33 bits. A bond dimension of 24 allows at most 4.58 bits. At 1 kHz it reaches 0.26 bits.

## Limits

- **Trap frequency.** The supplement of the paper says that the vibration in which all ions move together has the trap frequency. It is the highest one of every chain. It enters $\delta_0$ directly. For Fig. 2 the lowest vibration then has 2.07 to 2.17 kHz, and the paper says about 2 kHz. In Fig. 1 of the report all calculations use 2 kHz. In Fig. 2 of the report the couplings are divided by the $g_c$ of the same calculation.
- **Size of the drift.** The authors name slow drifts of the trap frequency as a source of error and show the effect of 0.3 kHz. They describe no measurement of the drift. If it was smaller, more points disagree with the calculations, and if it was larger, fewer. According to DMRG calculations of the audit, the points of six ions above $1.2\thinspace g_c$ would need a drift of 0.4 to 0.8 kHz to reach the calculation with their error bars.
- **Uniform coupling.** The lasers couple the 16th ion with 86% of the strength of the eighth. The paper leaves this out of its calculations, and we do the same.
- **Loss of coherence.** Our model assumes fast random fluctuations of the trap frequency, the same for all vibrations. Slow drifts from one repetition to the next act differently. The coherence times in Fig. S7 are our choice.
- **Accuracy of the variational state.** For six, 14 and 16 ions we estimate the numerical error of the variational and of the published ground states from the deviations from DMRG for ten ions at the same $g/g_c$. For 16 ions the evolution at strong coupling has no error estimate, and all its points are inconclusive.
- **Exact ground states of the old record.** For the six couplings from $g_c$ on for two ions, and the four for four ions, the solver behind `data/exact_qpt_n2_n4.csv` did not reach its own tolerance. For two ions the separate program confirms the values. For four ions no second calculation exists, and at $1.4\thinspace g_c$ the number of phonons is too small. We use the values for four ions only up to $1.2\thinspace g_c$, to judge the variational state in [figures.md](figures.md).

## How the work was done

AI assistants (Claude) wrote the programs, ran them and wrote the text under the direction of the author. No human has checked the results independently.

The comparison began as a record of the [gaussianx](https://github.com/LionSR/gaussianx) library. On 22 December 2026 an instance of Claude that had not taken part in the work audited the last changes of that record and passed them ([report](https://github.com/LionSR/gaussianx/pull/435#issuecomment-7932285452)). That audit covers the calculation with different limits on the phonons (`data/phonon_cutoff.csv`) and the text about it. It repeated the point of ten ions with at most ten phonons, but not the chain of 30 ions.

The old record compared the calculations with images of the published figures by eye. The following parts are new in this folder. The old audit does not cover them, but the one of 24 December 2026 does ([audit.md](audit.md)). It proposed the wording of the last corrections, and we compared them with the tables before we used them. The new parts are:

- the measured and published values in `data/measured.csv`, `data/measured_ramp.csv`, `data/mode_spectrum.csv`, `data/published_ground_states.csv` and `data/published_dynamics.csv`, and the comparison with them in `data/comparison.csv`,
- the ground states of ten ions with the lowest vibration at 2 kHz (`data/dmrg_ten_ions.csv`, `data/variational_ten_ions.csv`),
- the larger basis for four ions with four trap frequencies (`data/exact_dynamics_n4_larger_basis.csv`),
- the calculation for two ions (`data/two_ions.csv`, `data/two_ions_published.csv`, `data/two_ions_evolution.csv`), with the ramp and the loss of coherence,
- the report, the figures and all programs in `code/figure-reproduction/`.

The programs in `code/src/`, except `read_figures.py` and `compare_tables.py`, were made from the three programs of the old record, without changes of the calculations. Every stored run is identified by its settings, and those of the old runs are unchanged. The other tables in `data/` are the old ones.

- With the new programs we repeated the exact ground states, the vibrations of six ions, the exact evolution of two ions and of four ions in the basis of collective vibrations, the harmonic approximation and the variational evolution of two ions. They agree with the old tables.
- We did not repeat the variational ground states of the chains of Fig. 2 (`data/qpt_exp_sizes_bands.csv`, `data/qpt_exp_n10_pairs.csv`, `data/adiabatic_quench_s7.csv`) and of the uniform chains, DMRG with the limits in `data/phonon_cutoff.csv`, the evolution of four ions with a limit for each ion, and the variational evolution of four and 16 ions.
