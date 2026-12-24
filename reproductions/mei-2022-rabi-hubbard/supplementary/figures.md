# Supplementary figures of the paper

This file compares Figs. S2 and S5 to S10 of arXiv:2110.03227v3 with our calculations. Our figures have the same numbers. We read the published points and curves from the vector graphics of the paper. Figs. S9 and S10 are images, so we compare them by eye. `code/figure-reproduction/checks.py` prints the numbers of this file, unless another program is named. Figs. S1, S3 and S4 show the cooling and the calibration of the lasers, and we have no calculation for them.

Couplings and frequencies in kHz are divided by $2\pi$. The unit $g_c$ is the critical coupling of mean-field theory. The theories have the names of the report.

## Vibrations of six ions · Fig. S2

**Published:** The authors measure the six vibrations of a chain of six ions. They adjust the distances between the ions until the calculated frequencies agree with the measured ones. The distances then determine the hopping.

**Our calculation:** We use these distances and the frequency of the highest vibration, 2.47244 MHz, which we read from the figure. The hopping alone gives frequencies that differ from the published ones by up to 0.66 kHz. The paper also derives a small correction from processes that create and destroy pairs of phonons. With this correction the difference is at most 0.04 kHz. All calculations of the report contain it.

For the six ions of Fig. 2, which have other distances, the calculated frequencies differ from the measured ones by up to 0.50 kHz, and the lowest one by 0.16 kHz. This is comparable to the drift of the trap.

![Two panels. Left: measured spectrum of six ions with six peaks, which coincide with the calculated frequencies. Right: difference between our and the published frequencies for each of the six vibrations.](figS2.png)

**Figure S2. Vibrations of six ions.** **a**, Measured spectrum (points) and our frequencies (lines). **b**, Difference between our and the published calculated frequencies, without the correction (squares, first order) and with it (circles, second order).

## Uniform chains · Fig. S5

**Published:** To find the transition, the authors calculate ground states of up to 30 ions with equal distances, with DMRG and at most ten phonons per ion. The hopping is 26 kHz divided by the third power of the distance, and the lowest vibration has 2 kHz. The scaled correlation $N^{1/4}C$ should not depend on the number $N$ of ions at the transition. The curves for different $N$ cross at about $1.03\thinspace g_c$, for the two central ions and for two ions at half the length of the chain.

**Our calculation:** We use the variational state for the same chains. Up to $0.9\thinspace g_c$ it agrees with the published curves within 3% for the central ions. From $1.2\thinspace g_c$ on, its correlation is larger by 6 to 41%, because the published calculation allows too few phonons. DMRG with more phonons confirms this at one point, 30 ions at $1.6\thinspace g_c$ (Fig. 4a of the report). Between 1.02 and $1.06\thinspace g_c$ the variational state is less accurate, and the difference lies between −32 and 10%.

**Crossings:** The minimization finds two solutions. In the first one the mean of $\sigma^x$ vanishes from the start. In the second one the chain is displaced to one side, and we project the result onto even parity. We keep the solution with the lower energy. The second one is lower from $1.20\thinspace g_c$ on for two ions, from $1.06\thinspace g_c$ on for ten and from $1.04\thinspace g_c$ on for 20 to 30 ions. The correlation jumps where the solutions change.

| Numbers of ions | Central ions | Central ions, first solution only | Half chain |
|---|---:|---:|---:|
| 6 and 8 | 1.0425 | 1.0425 | 1.0531 |
| 8 and 10 | 1.0401 | 1.0401 | 1.0261 |
| 10 and 12 | 1.0384 | 1.0384 | 1.0414 |
| 12 and 16 | 1.0364 | 1.0364 | 1.0407 |
| 16 and 20 | 1.0303 | 1.0343 | 1.0310 |
| 20 and 24 | 1.0304 | 1.0327 | 1.0320 |
| 24 and 30 | 1.0302 | 1.0311 | 1.0324 |

The table lists the couplings, in units of $g_c$, at which the curves of two chains cross. From 16 ions on, all crossings lie between 1.03 and 1.04, which are neighbouring couplings of our calculation. The jump lies in the same interval. The calculation therefore shows only that the crossing lies there, which is consistent with the published value. Couplings between 1.03 and 1.04 would be needed to locate it. With the first solution alone, the crossings of the central ions still decrease with the number of ions. For half chains the crossings of six and eight and of ten and 12 ions exist only because of the jump.

**Exponents:** The paper plots the correlation between two ions at half the length of the chain against $N(g-g_c)$ and finds that the curves overlap near the transition. For 16 to 30 ions and $|N(g-g_c)|\le g_c$, the published curves differ by up to 24% of their mean, and ours by up to 26%. This overlap is too rough to test the exponents.

**Accuracy:** For 30 ions between 0.9 and $1.12\thinspace g_c$, a larger bond dimension (32 and 48 instead of 24) changes the correlations by at most a relative $1.4\times10^{-8}$, and another random start by $1.3\times10^{-4}$. All points met the tolerance of the solver, two of them (20 and 24 ions at $1.04\thinspace g_c$) only after more than 200 iterations. For four ions the exact ground state is known. The variational correlation is 0.96 of the exact one at $g_c$, 0.89 at $1.04\thinspace g_c$ and 1.01 at $1.2\thinspace g_c$. The state is thus least accurate near the transition, where the paper reads off the crossings.

![Three panels. Left: scaled correlation of the central ions of four chains against the coupling, with our curves above the published ones at strong coupling. Centre: the same near the transition. Right: crossing points against the number of ions.](figS5.png)

**Figure S5. Ground states of uniform chains.** **a**, Scaled correlation of the central ions, variational state (solid) and published DMRG (dashed). **b**, The same near the transition on a logarithmic scale. **c**, Coupling at which the curves of two chains cross. "First solution only" refers to the central ions.

## Five numbers of ions on one scale · Figs. 2(f) and S6

**Published:** Fig. 2(f) shows the scaled correlation of the central ions for five chains, and Fig. S6 each chain in its own panel. The paper concludes that theory and experiment agree for all sizes.

**Comparison:** The table gives the mean absolute deviation of the scaled correlation and the number of points within the error bar. The ten ions are those of Table 1 in the report.

| Ions | Points | Error bar | Exact | Exact, along the ramp | Published | Variational state |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 10 | 0.040 | 0.071 (3) | 0.136 (3) | 0.044 (6) | 0.076 (3) |
| 6 | 15 | 0.049 | – | – | 0.097 (4) | 0.233 (2) |
| 14 | 9 | 0.053 | – | – | 0.094 (2) | 0.145 (1) |
| 16 | 9 | 0.048 | – | – | 0.146 (5) | 0.197 (5) |

If the trap frequency may shift by up to 0.3 kHz, the variational state is compatible with 7, 9, 7 and 9 points for 2, 6, 14 and 16 ions, and the exact ground state of two ions with 7. The published curves are closer to the data. For six to 16 ions this probably has the same reason as for ten ions, a limit on the phonons that is too low. For two ions it is due to a displacement of the curve.

**Two ions:** At 0.81, 0.89 and $0.96\thinspace g_c$ the measured correlation $C$ is 0.062(21), 0.121(32) and 0.168(19). The exact ground state has 0.029, 0.041 and 0.060, and at most 0.034, 0.054 and 0.099 with the drift. A constant offset does not explain this, because the two points at weaker coupling have only 0.015(23) and 0.012(26). We do not know why the measured correlation starts to rise so early.

**Published curve of two ions:** As drawn, the published ground state is 1.19, 1.44, 1.61, 1.16 and 0.95 times the exact one at 0.7, 1.0, 1.1, 1.2 and $1.4\thinspace g_c$. The main reason is a displacement. At $1.4\thinspace g_c$ the limit on the phonons matters more. The curve has one vertex for every 0.2 kHz, and every vertex is drawn one step too far to the left. The table gives the largest difference in the correlation $C$ between the 37 vertices and our ground state for the stated lowest vibration of 2 kHz (`code/figure-reproduction/two_ions.py`).

| Position of the curve | Phonons per ion, at most | Largest difference |
|---|---:|---:|
| As drawn | 10 | 0.144 |
| One step further to the right | 9 | 0.026 |
| One step further to the right | 10 | 0.0025 |
| One step further to the right | 11 | 0.021 |
| Two steps further to the right | 10 | 0.149 |

With a lowest vibration of 2.003 kHz the third row becomes 0.0001. The curve thus follows from the stated parameters with at most ten phonons per ion. One step of the drawn axis is $0.0541\thinspace g_c$, which corresponds to $g_c=3.696$ kHz, while the stated parameters give 3.725 kHz. If the curve is moved back, its mean deviation from the experiment grows from 0.044 to 0.076 in the scaled correlation, with 3 instead of 6 points within the error bar.

**Couplings of the measured points:** In the paper the coupling rises as $a(1-e^{-t})$ with the time $t$ in ms. For 10, 14 and 16 ions in Fig. 2(f), the couplings of the measured points agree with this formula within a relative $1.2\times10^{-4}$, for times that are multiples of 0.05 ms. For two and six ions in Fig. 2(f) and for 14 ions in Fig. S6(d) they agree equally well with $a\sin[\pi(1-e^{-t})/4]$. The paper does not mention this sine. It may correct for the response of a device that sets the power of the lasers. Two conclusions follow. The measured points of two ions are not displaced like the published curve, because their couplings start from zero. And the last points of six, ten and 16 ions belong to times of 1.5, 1.3 and 1.5 ms, although the paper gives 1 ms as the longest time.

**Fourteen ions:** The couplings of the nine points in Fig. S6(d) are those of Fig. 2(f) times a factor that falls from 1.014 to 0.980. The correlations are the same. The sine explains the difference, but we cannot tell which axis is right. The form is therefore uncertain for every chain, not only for 14 ions. If the points of ten and 16 ions were converted to the sine like those of 14 ions, three points of ten ions and one of 16 ions would remain above $1.1\thinspace g_c$, with 59 to 79% and 64% of the calculated correlation instead of 51 to 65% and 35 to 47%. The paper does not give the constant of the sine for these chains, and the numbers depend on it.

![Two panels. Left: scaled correlation of five chains against the coupling, where the measured points of the longer chains lie below their calculated curves. Right: the points of 14 ions at the couplings of two published figures, with two calculations.](figS6.png)

**Figure S6. Scaled correlation of the central ions.** **a**, Experiment (points) and variational state (lines) for five chains. The vertical line marks the published transition at $1.03\thinspace g_c$. **b**, 14 ions with the couplings of Fig. 2(f) (filled) and of Fig. S6(d) (open). Shaded: range of the variational state if the trap frequency shifts by up to 0.3 kHz.

## Ramp up and down · Fig. S7

**Published:** The authors increase the coupling as in Fig. 2 and then decrease it again in the same way. They measure the mean magnetization of all ions. If the ions stayed in the ground state, it would return to −1. The measured final values are −0.81(4), −0.89(2), −0.88(3) and −0.82(4) for 2, 6, 10 and 16 ions. The paper explains this with the finite speed of the ramp and with a loss of coherence of the vibrations. For two ions it mentions a simulation in which a coherence time of hundreds of microseconds explains the slow return.

**Sequence:** The text of the paper says that the sequence is reversed on the way down. In the figure the coupling falls first in large and then in small steps, in the same order as it rose. The time axis of the figure does not decide this, because it is linear in the coupling. We follow the figure.

**Two ions:** We calculate the exact evolution along the sequence of the figure, 1 ms up and 1 ms down. The figure is not consistent about the coupling at the turning point. It prints 5.4 kHz, and its time axis has 1 ms at 5.40 kHz, but its ticks and the measured point lie at 5.50 kHz. We follow the ticks. The older tables `data/adiabatic_quench_n2_fock.csv` and `data/adiabatic_quench_s7.csv` end at 5.40 kHz, where the exact evolution has −0.52 instead of −0.49. For 6, 10 and 16 ions their largest coupling agrees with the figure within 0.02 kHz. For the loss of coherence we assume random fluctuations of the trap frequency, with the coherence time $T$ defined in the report. The program is `code/figure-reproduction/two_ions.py`.

| Calculation | At the turning point | At the end | Deviation, up | Deviation, down | Points within the error bar, of 21 |
|---|---:|---:|---:|---:|---:|
| Experiment | −0.24(7) | −0.81(4) |  |  |  |
| Exact evolution | −0.49 | −1.00 | 0.115 | 0.246 | 0 |
| Trap frequency lower by 0.3 kHz | −0.40 | −1.00 | 0.087 | 0.210 | 1 |
| Trap frequency higher by 0.3 kHz | −0.60 | −1.00 | 0.142 | 0.275 | 0 |
| Coherence time of 3 ms | −0.53 | −0.95 | 0.120 | 0.205 | 0 |
| Coherence time of 1 ms | −0.57 | −0.82 | 0.124 | 0.117 | 4 |
| Coherence time of 0.3 ms | −0.58 | −0.47 | 0.117 | 0.208 | 5 |

The ramp alone brings the magnetization back to −1, although the state in between is not the ground state. The return is therefore no sign that the ions stayed in the ground state. A coherence time of 1 ms gives the measured final value. It is shorter than the 3 ms that the authors measured for a single ion. No calculation gives the measured value at the turning point. If the way down mirrors the way up, the final values are −1.00 without and −0.76 with a coherence time of 1 ms, so the conclusion is the same.

The exact evolution would come close to the data on the way up, and also to the correlation of two ions in Fig. 2(f), if the lowest vibration were lower by 0.9 kHz or the coupling larger by 15%. Both mean deviations then fall from about 0.11 to about 0.05. These numbers are fitted, and the paper gives no reason for such an error. We mention them because a test of the calibration for two ions could decide whether the ramp explains the data.

**Longer chains:** We calculate only ground states. At the turning point the measured values are −0.73(3), −0.82(4) and −0.85(4) for 6, 10 and 16 ions. The ground states have −0.98, −0.95 and −0.99, and at most −0.94, −0.90 and −0.99 if the trap frequency shifts by up to 0.3 kHz. The measured magnetization is thus higher than in any of these ground states. The first points, before the ramp, already lie at −0.96 to −0.98 because of errors of preparation and detection, which is less than the difference.

![Four panels for 2, 6, 10 and 16 ions with the mean magnetization against the coupling. The measured points rise on the way up and do not return to their initial value on the way down. For two ions the exact evolution returns to minus one, and the evolution with a loss of coherence does not.](figS7.png)

**Figure S7. Coupling ramped up and down.** Filled circles: experiment, way up. Open circles: way down. Blue: exact evolution of two ions. Green: the same with a coherence time of the vibrations of 1 ms. Dotted: ground state for each coupling, with its range if the trap frequency shifts by up to 0.3 kHz.

## Limit on the phonons of four ions · Fig. S8

**Published:** The figure shows the evolution of four ions at 6 kHz with at most 6, 8 and 10 phonons per ion. The paper notes that the curves still change.

**Our calculation:** With the same limits our magnetization differs from the published one by 0.04 to 0.07 on average and by up to 0.29. In contrast, our calculation with at most eight phonons agrees with the published curves of Fig. 3(d, e) within 0.004 and 0.007 on average. The published Figs. 3 and S8 therefore do not belong to the same parameters.

A higher trap frequency brings our calculation closer to Fig. S8. With a shift by 0.7 kHz and the larger basis, the mean difference falls to 0.026 to 0.043. We conclude that Fig. S8 was probably calculated for slightly different frequencies. This is an inference, and the authors could decide it.

The curves of Fig. S8 are closer to the experiment than those of Fig. 3. Their mean deviation is 0.060 to 0.066 for the first and 0.069 to 0.070 for the second ion, with 25 to 29 and 20 to 22 of 41 points within the error bars. This agrees with the finding of the report that the evolution after 0.13 ms depends on the trap frequency more than the experiment can control.

![Four panels with the magnetization of the first and the second of four ions against time. The published curves on the left show no revival at 0.2 ms for the first ion, and our curves on the right do.](figS8.png)

**Figure S8. Four ions at 6 kHz with different limits on the phonons.** **a** and **c**, Published curves of Fig. S8. **b** and **d**, Our calculation with the same limits (blue) and with a basis of the collective vibrations with many more phonons (black). Circles: experiment.

## Phonons in the collective vibrations · Fig. S9

**Published:** The figure shows the number of phonons in each of the four collective vibrations at 6 kHz, calculated with at most 14 phonons per ion.

**Our calculation:** The second vibration, at −5.1 kHz, takes up most of the phonons. We compare its extrema by eye.

| Calculation | First maximum | Minimum | Second maximum | At 393 µs |
|---|---:|---:|---:|---:|
| Published, by eye | 5.9 | 1.15 | 7.8 | 2.6 |
| Exact, up to 33 quanta | 5.99 | 1.16 | 8.59 | 2.53 |
| Exact, up to 27 quanta | 5.85 | 1.26 | 8.05 | 2.67 |
| Variational state | 5.95 | 0.04 | 8.27 | 0.16 |

The quanta are those of the second vibration. The published second maximum is lower than ours. The limit of 14 phonons per ion may explain this, but we did not test it. The variational state has much too few phonons at the minima.

![Number of phonons in four vibrations against time. The second vibration reaches 6 and 8.6 phonons, and the others stay below one.](figS9.png)

**Figure S9. Phonons in the four collective vibrations of four ions at 6 kHz.** Solid: exact. Dotted: variational state. Crosses: published values of the second vibration, read by eye.

## Harmonic approximation · Fig. S10

**Published:** The figure compares the harmonic approximation with the exact evolution of four ions. Its caption refers to Fig. 2(d, e) and means Fig. 3(d, e). The paper explains with this approximation why the spins stay close to their initial state at weak and leave it at strong coupling.

**Our calculation:** At 1 kHz the harmonic approximation agrees with the exact magnetization within 0.022 during 0.4 ms. At 6 kHz one solution of the linear equations grows by a factor of $e$ in 0.03 ms, for four as well as for 16 ions. The magnetization then falls below −1, the smallest possible value, after 0.030 and 0.040 ms for the first and the second of four ions, and after 0.150 and 0.048 ms for the first and the eighth of 16 ions. At 1 kHz there is no such solution. This confirms the explanation of the paper.

![Two panels with the magnetization of the first and the second of four ions against time. At 1 kHz the harmonic approximation stays close to the exact curves. At 6 kHz it falls below minus one within 0.04 ms.](figS10.png)

**Figure S10. Harmonic approximation for four ions.** **a**, Weak coupling. **b**, Strong coupling. Solid: exact. Dash-dotted: harmonic approximation.
