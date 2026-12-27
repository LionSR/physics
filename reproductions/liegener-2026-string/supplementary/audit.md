# Audit

Passed, 25 December 2026. The audited version has the digest 66f96a2cd22f0735. An instance of Claude that did not write the comparison checked it against arXiv:2612.15713v1 (source of the text and vector graphics) and separate programs for the SU(2) and $Z_2$ models. Not checked: the arXiv page for ancillary files, a fresh installation of the environment, the energies in Figs. 2a and 2c, the values in Fig. 3, correlations between the measured errors, a plaquette with the electric energy of all four links, and the convergence below $g=0.5$ beyond $j\leq8$.

**Change after the audit.** On 27 December 2026 the spelling of the formula $Z_2$ was corrected so that GitHub shows it. The digest is now 12fff68e6cde525f. Another instance of Claude that did not write the comparison confirmed that undoing this replacement gives the audited files byte for byte. The content was not audited again.

**Earlier rounds.** In the first round the numbers of the SU(2) model were right, but several statements were not. The report said that the difference between SU(2) and $Z_2$ almost vanishes without the cutoff, although it had not calculated the $Z_2$ model. Only the fall of the magnetic energy almost vanishes. The report used the level crossing and the breaking of the string as the same thing, but in the full theory they lie at different masses. It did not credit the range $g\lesssim1.35$ that the authors give for their criterion, and it reported their warnings about the cutoff incompletely. The summary left out the lower bound $g=0.5$, and the measured points were not scored. In the second round the new calculation for $Z_2$ was right. The density was offered as a criterion without the condition that the state is even under the reflection. The sign of the change at $g=1.14$ was attributed to the cutoff, although it is the same without it. The weight 3/8 from the paper was not credited, and the measured density of mesons, which is more sensitive than the total density, was not mentioned. All of this has been corrected.

1. **Yes.** The version, the panels and the quantities are named correctly. The points in Figs. 2b, 2d and 4 agree with a reading by eye, and the program that reads the vector graphics gives the stored tables again.
2. **Yes.** Measured, published and calculated values are kept apart.
3. **Yes.** The Hamiltonian, the signs and the limit on both links agree with the paper, and so do its matrix elements. The weight 3/8 in the report is the value with the cutoff. This audit finds 3/4 when $j=1$ is allowed, which the report does not say.
4. **Yes.** The two inferred couplings and the three adjusted factors of the $Z_2$ model are disclosed. No adjusted quantity counts as agreement.
5. **Yes.** The numbers agree with `data/`, and the statements in words follow from them.
6. **Yes.** Both SU(2) theories are scored on the same 48 points. The $Z_2$ model is adjusted to SU(2) and not to the experiment, so it has no score.
7. **Yes.** The numerical errors are stated, and the checks can fail. The report says that the comparison with the published curves leaves out 1% around the level crossing.
8. **Yes**, in an existing environment and not in a fresh one. All five data tables and both figures are identical to the stored files, and the claim check passes.
9. **Yes.** Two separate SU(2) programs and a separate $Z_2$ program agree with the stored values, as listed below.
10. **Yes.** The conclusions are limited to this model and to couplings from $g=0.5$ upwards, and they name the condition on the reflection. The report does not blame the device for the effect of the cutoff.

## Calculations of this audit

The first SU(2) program keeps both links and builds the gauge-invariant states of each site, without fixing a gauge. The second uses the full space of links, fermions and static charges and adds a penalty for violations of Gauss's law. Both start from the Hamiltonian of the paper with its complex phases. They agree in the energy, the density and the plaquette to at least eight digits for $j\leq1/2$, 1 and 3/2 at $g=1.138$ and $m=0.1$ and 0.5.

- **Matrix elements with $j\leq1/2$.** There are nine states. The plaquette term moves the string with the amplitude $1/g^2$ and creates a loop on the broken string with $2/g^2$. The hopping breaks the string with $1/(2\sqrt2)$. The weights of the hopping from the symmetric and the antisymmetric string to the loops are 3/8 and 5/8, which fixes the relative sign of the two hopping terms.
- **Transition at $g=1.138$.** The table gives the values just below and just above the level crossing.

| Limit | States | Crossing | Mass with $\rho=1/2$ | Density | Change of the size of $\langle H_B\rangle$ |
|---|---:|---:|---:|---|---:|
| $j\leq1/2$ | 9 | 0.36876 | 0.36876 | 0.971 to 0.111 | −45.4% |
| $j\leq1$ | 19 | 0.13271 | 0.13271 | 0.972 to 0.288 | −9.9% |
| $j\leq3/2$ | 29 | 0.07472 | 0.07472 | 0.979 to 0.495 | −4.3% |
| $j\leq6$ | 119 | 0.06630 | 0.07462 | 0.981 to 0.541 | −3.1% |

- **Other couplings.** In the full theory the change of the magnetic energy is −0.4% at $g=1.20$ and +0.2% at $g=1.21$. With $j\leq1/2$ it is −1.5% at $g=1.38$ and +2.6% at $g=1.39$. The full theory has a level crossing at $g=1.03$ and none at $g=1.02$. With $j\leq8$ there is no jump of the density above $m=10^{-4}$ at six couplings from $g=0.31$ to 0.5.
- **$Z_2$ model.** With the three conditions of the paper and $j\leq1/2$, the magnetic energy goes from −1.316 to −2.004 at $g=1.138$. Adjusted to the full SU(2) theory, its size grows by 19.5, 24.9, 36.5 and 66.1% at $g=1.10$, 1.138, 1.20 and 1.30.
- **Any positive couplings.** Of 4000 random sets of factors, 3578 had a level crossing in the range of masses that was searched. The size of the magnetic energy grew in all of them, in some by almost nothing, and the density above the crossing was zero. In a second set of 2500, the density just below the crossing was as low as 0.0006. A density alone therefore does not exclude a $Z_2$ model.
- **Measured points.** Of the 48 points after error mitigation, 38 lie within their error bar of the model with $j\leq1/2$ and 26 within that of the full theory. The three magnetic energies of the broken string are too small in size by 2.2, 3.3 and 2.5 error bars. The density of mesons at the first two points above the crossing is 2.1 and 2.6 error bars above zero.
