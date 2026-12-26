# Trapped ions in the Rabi-Hubbard model: four calculations and one experiment

A comparison with Q.-X. Mei et al., *Experimental Realization of the Rabi-Hubbard Model with Trapped Ions*, [Phys. Rev. Lett. **128**, 160504 (2022)](https://doi.org/10.1103/PhysRevLett.128.160504), [arXiv:2110.03227v3](https://arxiv.org/abs/2110.03227v3).

Sirui Lu. Draft 0.1.0, December 2026. The authors of the experiment were not involved.

**Summary.** Mei et al. couple the spins of up to 16 trapped ions to the vibrations of the ion chain. They increase the coupling slowly to cross a phase transition, and they switch it on suddenly to watch the spins evolve. We compare the data with four calculations. In chains of six to 16 ions, the correlations between the spins rise where the calculations predict it, if the trap frequency may drift by 0.3 kHz. At stronger coupling, the central ions of these chains are less correlated than calculated. One possible reason is that the coupling rises too fast for the ions to stay in the ground state. For neighbours in the chain of ten ions the published calculation comes closer to the data, but only because it allows too few quanta of vibration. After a sudden start at strong coupling, two ions follow the exact evolution with a smaller amplitude. For four ions the fast decay at the start agrees with the exact evolution. After 0.13 ms the calculation depends too strongly on drifts of the trap to be tested. For 16 ions the paper shows no calculation. Our approximate one comes close to the data, but its accuracy is unknown.

## The experiment

Two internal states of an ion act as a spin. A row of trapped ions also vibrates, and a quantum of vibration is called a phonon. The ions repel each other, so phonons hop from one ion to the next. Mei et al. use lasers to couple the spin of every ion to its own vibration. The result is the Rabi-Hubbard model, a chain of spins that exchange energy with moving phonons.

At weak coupling the ground state has almost no phonons, and the spins are independent. Above a critical coupling the lowest vibration of the chain is displaced to one of two sides, and all spins turn with it. The ground state is a superposition of both possibilities, in which distant spins are correlated. The simplest estimate, mean-field theory, gives the critical coupling $g_c=\sqrt{\omega_0\delta_0}/2$, where $\omega_0$ is the frequency of the spins and $\delta_0$ that of the lowest vibration, both relative to the lasers. We use this $g_c$ as the unit. The paper calculates that the transition lies at $1.03\thinspace g_c$.

In the first experiment all spins start in the lower state and without phonons. The coupling $g$ rises within about 1 ms, and then the authors measure how strongly two spins are correlated. The correlation $C_{ij}$ of the ions $i$ and $j$ is zero for independent spins, and one for spins that are always parallel or always antiparallel. In the second experiment all spins start in the upper state. The coupling is switched on at once, and the magnetization $\langle\sigma_z\rangle$ of single ions is followed for 0.4 ms, at a weak and at a strong coupling. It is one at the start, and zero when a spin is found equally often in both states.

The paper compares the first experiment with calculated ground states, and the second one, for two and four ions, with a solution of the Schrödinger equation. It reports good agreement in both cases, and it shows no calculation for the evolution of 16 ions. We ask how good the agreement is, whether the published calculations are accurate, and what a calculation gives for 16 ions. We use four methods.

- **Exact.** We solve the Schrödinger equation for two and four ions with a limited number of phonons. This is reliable if more phonons do not change the result.
- **DMRG.** The density-matrix renormalization group is the standard method for ground states of chains. It also needs a limit on the number of phonons. We use it for ten and 30 ions.
- **Variational state.** In this ansatz the phonons are displaced depending on the spins. It has no limit on the number of phonons and can also follow 16 ions in time. It is an approximation, and only the other methods show how accurate it is.
- **Harmonic approximation.** Every spin is replaced by an oscillator. This holds as long as the spins stay close to their initial direction. It shows whether this direction is unstable, but not what happens afterwards.

## Results

### In a chain of ten ions the correlations rise near the predicted coupling, but more slowly

Figure 1 shows five pairs of spins in a chain of ten ions. Below 4.5 kHz all correlations are small. At larger couplings they rise, in the experiment as well as in the calculations. DMRG and the variational state agree with each other, except close to the transition.

How precisely the data locate the transition depends on the trap. The authors name slow drifts of its frequency as a source of error. They show the effect of a drift by 0.3 kHz, but no measurement of the drift. Such a drift is small compared with the 2.5 MHz of the trap. However, the model contains only the difference from the frequency of the lasers, which is 2 kHz for the lowest vibration. The drift therefore moves the critical coupling by about 0.35 kHz (shaded areas). If we allow it for every point separately, 41 of the 45 points are compatible with the calculation.

However, the five pairs at one coupling were measured together and share the same drift. With one drift for each coupling, at most 30 points agree. The one that fits best grows with the coupling, so the measured correlations rise more slowly than the calculated ones. At the two largest couplings no drift fits all pairs.

![Six panels. Five show the correlation of one pair of ions against the coupling, measured and calculated. The sixth shows all pairs at the largest coupling, where the measured correlation decays more slowly with the distance than the calculated one.](fig1.png)

**Figure 1. Ground states of ten ions.** **a** to **e**, Correlation of five pairs of ions against the coupling. **f**, All five pairs at the largest measured coupling, against the distance. Circles: experiment, with one standard error. Lines: calculations with the lowest vibration at 2 kHz, as stated in the paper. The solid and the dotted line nearly coincide. Shaded: range of the variational state if the trap frequency shifts by up to 0.3 kHz.

At the two largest couplings the pairs deviate in different ways (Fig. 1f). The central ions reach only half to two thirds of the calculated correlation, whereas the two most distant pairs exceed it. The measured correlation thus decays more slowly with the distance. At the largest coupling the most distant pair has 0.38(7) of the correlation of the nearest pair, and 0.12 in the calculation. For all couplings up to 6 kHz and all drifts the calculated ratio stays below 0.22. A loss of contrast cannot explain this, because it reduces all pairs by nearly the same factor. The evaluation of the data explains only a small part. It cannot give negative values, so small correlations come out too large, as the authors note. We estimate that this causes less than a quarter of the excess of the most distant pair.

**Table 1. Agreement for ten ions.** Mean absolute deviation from the experiment for nine couplings, and in parentheses the number of points within the error bar. The error bar is the median. The published calculation is closer for the first three pairs, but its numerical error is larger (Fig. 4).

| Ions | Points | Error bar | Published DMRG | DMRG, 24 phonons | Variational state |
|---|---:|---:|---:|---:|---:|
| 5 and 6 | 9 | 0.031 | 0.075 (2) | 0.108 (1) | 0.114 (1) |
| 4 and 6 | 9 | 0.028 | 0.047 (5) | 0.072 (3) | 0.076 (3) |
| 4 and 7 | 9 | 0.028 | 0.040 (5) | 0.046 (4) | 0.047 (4) |
| 3 and 7 | 9 | 0.022 | 0.035 (5) | 0.027 (5) | 0.027 (5) |
| 3 and 8 | 9 | 0.026 | 0.039 (4) | 0.033 (5) | 0.033 (5) |
| all | 45 | 0.028 | 0.047 (21) | 0.057 (18) | 0.060 (18) |

### At stronger coupling, the central ions of longer chains are less correlated than calculated

Figure 2 compares five chains. For six to 16 ions the correlation rises where the calculations predict it, if the trap frequency may drift by 0.3 kHz. For two ions it starts to rise at a smaller coupling. Between 0.8 and $1.0\thinspace g_c$ it is two to three times as large as calculated, which such a drift does not explain.

Above $1.1\thinspace g_c$ two ions have at least 90% of the calculated correlation, but the central ions of the chains with six to 16 ions only 35 to 81%. The drift alone cannot explain the points for six ions above $1.2\thinspace g_c$ and for ten ions at the largest coupling, which lie below the shaded areas. For 14 and 16 ions it could explain the difference, if the trap frequency was too high at every one of these points.

![Five panels for chains of 2, 6, 10, 14 and 16 ions, with the correlation of the two central ions against the coupling. For two ions the points are closer to the ground state than to the evolution along the ramp. For longer chains they lie below the calculated curves at large coupling.](fig2.png)

**Figure 2. Correlation of the two central ions for five chain lengths.** The coupling is in units of the critical coupling $g_c$ of mean-field theory. Circles: experiment, with one standard error. Long dashes in **a**: exact evolution of two ions while the coupling rises within 1 ms. All other lines are ground states. The published curve in **a** is drawn 0.2 kHz too far to the left (see Limits). Shaded: range of the calculation if the trap frequency shifts by up to 0.3 kHz, blue for the exact ground state and red for the variational state.

The authors name three more reasons for deviations: a ramp that is too fast, a loss of coherence of the vibrations, and errors of detection. The error rates in the paper reduce the correlation of neighbours by 13 to 16%, which alone is not enough. Together with a drift that may differ from point to point it is enough for most points, but not for six ions above $1.3\thinspace g_c$ and, by a little, for ten ions at the largest coupling. The other two reasons can be tested for two ions. Along the ramp the exact evolution reaches less than half of the ground-state correlation at $1.22\thinspace g_c$ (Fig. 2a), and at larger couplings a loss of coherence reduces it further. Even for two ions the ramp is thus too fast to stay in the ground state. The measured correlation of two ions is nevertheless closer to the ground state, which we cannot explain.

In longer chains the ramp should matter more, because the energy gap at the transition becomes smaller. The authors think that the ramp and the loss of coherence can be the dominant errors there. This may explain a part of the missing correlation, but we cannot calculate it.

The authors also ramp the coupling up and down again. For two ions the spins come back close to their initial state, and the paper concludes that short chains stay relatively close to the ground state. The calculation does not support this. The exact evolution returns completely, although the state in between is not the ground state. The spins of the experiment do not return completely. A coherence time of the vibrations of about 1 ms explains the final value, but not the one at the turning point ([supplementary/figures.md](../supplementary/figures.md)).

### At strong coupling, two ions follow the exact evolution with a smaller amplitude

Figure 3 shows the evolution after the coupling is switched on. At strong coupling the magnetization of two ions oscillates during the whole 0.4 ms. For about 0.3 ms the exact evolution has its minima and maxima at the right times, but the measured oscillation is smaller by about 16%. Most of this loss is not specific to strong coupling, because at weak coupling the magnetization is smaller by 12%. Only 56 of the 160 points lie within the error bars, which contain only the statistical error (Table 2).

![Five panels with the magnetization of single ions against time, for 2, 4 and 16 ions. At weak coupling it stays near one. At strong coupling it oscillates for two ions and decays for four and 16 ions.](fig3.png)

**Figure 3. Magnetization after the coupling is switched on.** Circles: experiment, with the statistical error, for weak coupling (open) and strong coupling (filled). Lines: calculations. Shaded: range of the exact evolution at strong coupling if the trap frequency shifts by up to 0.3 kHz. For 16 ions there is no exact result and no published curve. The harmonic approximation leaves the panels at strong coupling because it diverges.

Weak coupling tests none of the theories. The spins hardly move, and all calculations agree with each other within the error bars. The measured values are lower by 0.10 to 0.16 on average, also at the beginning, when all spins should be up. The authors attribute this to errors of preparation and detection.

**Table 2. Agreement of the evolution at strong coupling.** Mean absolute deviation of the magnetization from the experiment, and in parentheses the number of points within the error bar. The coupling is 7 kHz for two ions and 6 kHz otherwise. The numbers for 16 ions are inconclusive, because the numerical error is unknown.

| Ion | Points | Error bar | Exact | Published | Variational state |
|---|---:|---:|---:|---:|---:|
| 2 ions, first | 160 | 0.067 | 0.122 (56) | 0.125 (51) | 0.142 (39) |
| 4 ions, first | 41 | 0.071 | 0.084 (24) | 0.091 (22) | 0.086 (22) |
| 4 ions, second | 41 | 0.070 | 0.101 (15) | 0.083 (19) | 0.104 (17) |
| 16 ions, first | 41 | 0.050 | – | – | 0.057 (21) |
| 16 ions, eighth | 41 | 0.050 | – | – | 0.082 (13) |

### For four ions the trap frequency limits the test

At strong coupling the spins of four ions lose their magnetization within 0.05 ms, as calculated (Fig. 3b, c). Up to 0.13 ms the exact evolution lies within the error bars at ten of 14 points for the first ion and at six of 14 for the second. Later the measured values stay close to zero, whereas the exact evolution shows a revival around 0.2 ms. This is no evidence against the model, because the revival depends on the trap frequency. If this frequency is higher by 0.3 kHz, most of the revival disappears for both ions. From about 0.13 ms on, such a drift changes the calculation by more than an error bar at most points, and the data no longer test the model.

### For 16 ions one calculation comes close, but its accuracy is unknown

The paper argues that methods based on matrix product states are not applicable to this evolution, because the entanglement grows quickly. The variational state belongs to these methods. At strong coupling it follows the slow decay of the first ion (Fig. 3d) and the fast decay of the eighth ion (Fig. 3e). Later the measured magnetization of the eighth ion stays higher than the calculated one by about 0.08.

This does not show that the calculation is right. The entanglement of the spins comes close to the largest value that the state can represent, the energy changes by 3% although it should be constant, and we have not repeated the calculation with larger matrices. For four ions, where the exact evolution is known, the variational state is accurate to 0.07 during the first 0.1 ms, but later the difference reaches 0.28.

The harmonic approximation shows why the spins turn only at strong coupling, which is how the paper uses it. There small deviations from the initial state grow exponentially, and the approximation fails after 0.03 to 0.15 ms.

### The published calculations for ten and for four ions allow too few phonons

For the nearest pairs in the chain of ten ions the published curve is closer to the data than ours (Table 1). This is not a success of the theory. The published calculation allows at most ten phonons on each ion, and with this limit our DMRG reproduces it. The same limit reproduces the published curve of two ions, apart from its displacement (see Limits). With a limit of 24 phonons the correlation of neighbours becomes larger, by 30% at 6 kHz, and agrees with the variational state, which has no limit (Fig. 4a). In a chain of 30 ions at $1.6\thinspace g_c$ even 20 phonons are not enough.

The published evolution of four ions at strong coupling agrees with our calculation if we allow at most eight phonons per ion. With more phonons it changes, first in the number of phonons and after about 0.15 ms also in the spin of the second ion (Fig. 4b, c). The exact evolution in Fig. 3 therefore uses a different basis with many more phonons.

![Three panels. Left: the calculated correlation grows with the largest allowed number of phonons, and the published values lie at the limit of ten. Centre and right: number of phonons and magnetization of the second of four ions against time for several limits.](fig4.png)

**Figure 4. Limit on the number of phonons per ion.** **a**, Correlation of the central ions in the ground state of ten ions at 6 kHz and of 30 ions in a uniform chain. Crosses: published values at the limit of ten, which the paper states for uniform chains and which we infer for ten ions. Dotted lines: variational state, which has no limit. **b**, Phonons on the second of four ions after a coupling of 6 kHz is switched on. **c**, Magnetization of this ion. Blue: at most 6, 8 and 10 phonons per ion. Black: basis of the four collective vibrations. Dashed: published curve.

### What remains of the published conclusions

**Table 3. Conclusions of the paper, and the result of this comparison.**

| Published conclusion | Result |
|---|---|
| The correlations rise near the calculated transition. | True for six to 16 ions if the trap frequency may drift by 0.3 kHz, which is too much to distinguish $1.03\thinspace g_c$ from $g_c$. For ten ions the correlations rise more slowly than calculated, and for two ions the rise starts earlier. |
| The measured correlations agree well with DMRG. | Above $1.1\thinspace g_c$ the central ions of chains with six to 16 ions have only 35 to 81% of our calculated correlation, and 44 to 110% of the published one, which allows too few phonons. |
| The correlation decays slowly with the distance, which is characteristic of this phase. | At the two largest couplings it decays even more slowly than calculated. |
| The evolution of two and four ions agrees well with the exact solution. | For two ions the timing agrees, but the amplitude is smaller. For four ions the fast decay agrees, and after 0.13 ms the data do not test the model. |
| Matrix product states are not applicable to the evolution of 16 ions. | Open. The variational state comes close to the data, but it has not been shown to converge. |

## Methods

**Model.** Let $\sigma_i$ be the spin operators and $a_i$ the phonon operator of ion $i$. The Hamiltonian is

$$
H=\sum_i\left[\frac{\omega_0}{2}\sigma_i^z+\omega_ia_i^\dagger a_i+g\thinspace\sigma_i^x(a_i+a_i^\dagger)\right]+\sum_{i\lt j}t_{ij}(a_i^\dagger a_j+a_j^\dagger a_i).
$$

All values in kHz are divided by $2\pi$. The hopping $t_{ij}$ falls with the third power of the distance. For the ground states $\omega_0$ lies between 28 and 53 kHz, and the lowest vibration has $\delta_0=2$ kHz. After the sudden start $\omega_0=2$ kHz, and the vibrations lie between −29 and 29 kHz for two and four ions and between −63 and 63 kHz for 16 ions. In the ground state the mean of $\sigma_i^x$ vanishes by symmetry, so $C_{ij}=|\langle\sigma_i^x\sigma_j^x\rangle|$.

**Parameters.** We use the distances between the ions that the authors fitted to the measured frequencies of the vibrations. The highest of these frequencies belongs to the vibration in which all ions move together, and it equals the trap frequency. With these values the lowest vibration lies at 2.07 to 2.17 kHz. The paper sets it to 2 kHz, and the measured spectra give 1.95 to 2.06 kHz. In Fig. 1 we shift the trap frequency so that the value is 2 kHz. In Fig. 2 the couplings are ratios to $g_c$, and most of the difference cancels. All ions have the same coupling.

**Exact solutions and DMRG.** For two ions more phonons change the magnetization by less than 0.002. For four ions at 6 kHz we use the four collective vibrations with at most 5, 33, 8 and 5 quanta. In DMRG each ion has one site for the spin and one for the phonons, and the bond dimension is 30.

**Variational state.** The spins form a matrix product state with bond dimension 24. The phonons form a Gaussian state that is displaced in proportion to every $\sigma_j^x$. For ground states we minimize the energy and project the result onto the symmetric sector of the ground state. The evolution follows from the time-dependent variational principle in steps of 2 µs, with bond dimension 8 for two, 16 for four and 24 for 16 ions at strong coupling.

**Ramp.** For two ions the coupling rises as $1-e^{-t/\tau}$ with $\tau=1$ ms and stops after 1 ms. The couplings of the measured points in Fig. 2a follow a sine of this form instead, which changes the calculated correlation by at most 0.02. For the loss of coherence we assume that the trap frequency fluctuates randomly. This reduces the coherence between states with $n$ and $m$ phonons by $e^{-(n-m)^2t/T}$, where $T$ is the coherence time. The authors measured 3 ms for a single ion.

**Measured values.** The paper has no table of its data, but its figures are vector graphics. We read the markers, error bars and published curves from the source files on arXiv. The reading error is below 0.0001. The error bars of Fig. 3 are those expected from 200 or 400 repetitions, without systematic errors. A point is inconclusive in `data/comparison.csv` if the numerical error of the theory exceeds the error bar or is unknown.

## Checks

- **Two ions from scratch.** A separate program without the library confirms the ground state, the evolution and the ramp of two ions.
- **Published curve of two ions.** Moved to the right by one step of its grid, 0.2 kHz, it agrees within 0.003 with our ground state for the stated parameters and at most ten phonons per ion. As drawn, it differs by up to 0.14.
- **Limit of ten phonons.** With at most ten phonons our DMRG agrees with the published curves of all five pairs within 0.012. With nine or eleven the difference at 6 kHz is about 0.03.
- **Two methods for ten ions.** Above 5.2 kHz, DMRG and the variational state differ by at most 0.4% for all pairs. At 4.9 kHz the variational state is too low by a quarter for neighbours.
- **Phonons of four ions.** With a smaller basis of collective vibrations the magnetization changes by up to 0.032, less than half of the error bar.

All checks with their numbers are in [supplementary/checks.md](../supplementary/checks.md). [supplementary/figures.md](../supplementary/figures.md) compares the supplementary figures of the paper with our calculations.

## Limits

- **Ground states instead of a ramp.** For more than two ions, the calculations of Figs. 1 and 2 leave out the ramp, the loss of coherence and the errors of detection.
- **Inferred limits.** The paper states the limit of ten phonons for a uniform chain only. For two and ten ions it follows from our checks. The limit of eight for four ions is the one among 6, 8 and 10 that fits the published curves.
- **Longer chains.** For six, 14 and 16 ions the only ground state without a limit on the phonons is the variational one. We tested it against DMRG for ten ions, and for 30 ions at one coupling.
- **Two ions.** The published curve of the ground state is drawn one step of its grid, 0.2 kHz, too far to the left. We compare the data with the curve as it is drawn, and mention where the displacement matters. The measured points are not displaced, because their couplings follow a sine of the ramp and start from zero (see the next point).
- **Two forms of the coupling axis.** For 14 ions the paper plots the same points at couplings that differ by up to 2% between two figures. In one figure they follow the ramp of the paper, and in the other one a sine of it, which the paper does not mention. We cannot tell which is right. All nine points are therefore inconclusive. In Fig. 2(f) of the paper the points of ten and 16 ions follow the ramp, and those of two and six ions the sine, so the question is open for all chains. If the points of ten and 16 ions were converted to the sine like those of 14 ions, their couplings above $1.1\thinspace g_c$ would be smaller by 2 to 4%, and the lowest value of 35% would become 52%. The central ions would still be less correlated than calculated.
- **Not compared.** The entanglement and the numbers of phonons in the paper are calculations. We use them only to infer the limits on the number of phonons.
