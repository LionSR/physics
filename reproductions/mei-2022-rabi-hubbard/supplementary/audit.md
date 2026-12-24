# Audit

Passed, 24 December 2026. The audited version has the digest 2b26f0af55eee577. An instance of Claude that did not write the comparison checked it against arXiv:2110.03227v3 (text, source and vector graphics), the tables and its own programs. Not checked: the evolution of 16 ions, the long variational runs, the uniform chains beyond four ions, DMRG for 30 ions, and a fresh installation of the simulation library.

**Earlier rounds.** The first round confirmed the data and most numbers, but not all explanations. The report explained the published ground state of two ions by a wider coupling axis, although the curve is drawn one grid step too far to the left. The count of 41 compatible points gave every point its own drift of the trap frequency. The drift was called reported, although the authors only show its effect. Two figures cut off measured points. In the second round the report put the points of two ions on the ramp instead of a sine of it, and left out what the two forms mean for ten and 16 ions. In the third round the report did not say that it uses the constant of 14 ions for this, which this audit had overlooked in its own proposal. It also put the points of Fig. S7 on the sine, although they follow the ramp. All of this has been corrected, the points of the third round in the wording that this audit proposed.

**After the audit.** The spelling of formulas in `paper/report.md` was changed, because GitHub did not show them correctly. Another instance of Claude that did not write the comparison compared the report and the data with the audited version (digest 2b26f0af55eee577) on 24 December 2026. No number, word or meaning changed. The digest is now 8ea4582a48482d94.

1. **Yes.** Experiment, version, panels, quantities and units are right. A separate reading of the figures gives all 97 points of Fig. 2, with their error bars, and all 648 points of Fig. 3 within 0.0002.
2. **Yes.** The text, the column names and `LICENSE` separate measured, published and calculated values.
3. **Yes.** Hamiltonian, critical coupling, initial states, ramp and parameters of the chains agree with the paper. The report says which effects the ground states leave out.
4. **Yes.** All inferred, assumed and fitted parameters are named as such, also the assumption behind the sine for ten and 16 ions.
5. **Yes.** The numbers in the text, the tables and the figures agree with `data/`, and the statements in words follow from them.
6. **Yes.** The theories are compared at the same points, and every measured point is visible in the figures.
7. **Yes.** The checks of the phonon limits and of the displaced curve include cases that fail. Separate DMRG calculations confirm the variational state of 6, 14 and 16 ions within 0.7% from 1.12 to $1.3\thinspace g_c$. If the trap frequency is higher by 0.3 kHz, it is too low by up to 23% close to the transition, which changes no statement.
8. **Yes.** All 17 documented commands ran in a fresh environment. The figures and tables are identical to the shipped ones, and the claim check passes. The short simulation programs agree with their tables, but ran in an existing installation.
9. **Yes.** Separate programs give the ground state of two ions within 1e-5, its evolution along the ramp within 3e-4, the evolution of four ions with 6, 8 and 10 phonons within 3e-7, and DMRG for ten ions within 1e-4.
10. **Yes.** The conclusions follow from the tables. The report leaves open what it cannot decide, such as the form of the coupling axis and the accuracy for 16 ions.

## Calculations of this audit

- **Drift of ten ions.** DMRG at 21 trap frequencies gives best common shifts of −0.24, −0.10, 0.00, 0.07 and 0.17 kHz from 4.57 to 5.26 kHz. At most 30 points agree. At 5.38 and 5.60 kHz the sums of squares are 29 and 74.
- **Drift of six ions.** To reach the upper ends of the five error bars above $1.2\thinspace g_c$, DMRG needs a trap frequency that is higher by 0.36, 0.35, 0.61, 0.79 and 0.77 kHz.
- **Sine for ten and 16 ions.** With the constant of 14 ions, the couplings above $1.1\thinspace g_c$ shrink by 2 to 4%, and the lowest correlation of all chains is 52% of the calculated one. If one curve in kHz holds for all chains, they shrink by 1 to 2%, and the lowest value is 41%. The central ions are less correlated than calculated in both cases.
- **Sine for two ions.** It changes the correlation along the ramp by at most 0.02.
