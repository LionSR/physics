# Audit

Passed, 24 December 2026. The audited version has the digest 6476da7d48dac90d. An instance of Claude that did not write the comparison checked it against arXiv:2412.17801v2 (text, source and vector graphics), the data release, arXiv:2611.19313v1 and separate programs. Not checked: the printed PNAS article, the spin-projected superpositions on twelve sites beyond four atoms, and the computing costs.

**Earlier rounds.** In the first round the numbers, tables, figures and the proof were right, but several statements were not. The limit for mixtures lacked the condition of low temperature. Shared neighbours were said to explain the whole excess on the diagonal at high temperature, and the size of the excess had no doping range. Two approximations were called close to the exact solution without naming the one spin axis for which this holds. Negative weights were given as the reason why the limit does not apply to the Monte Carlo calculation. A deviation in another experiment was called the same. The linear interpolation of the published calculation and the other temperatures in Fig. S6 were not mentioned. In the second round one heading lacked the doping, and the note on Fig. S6 lacked its criterion. The Methods did not describe the sum of the spin-projected superpositions, which the first round had overlooked. All of this has been corrected, the points of the second round in the wording that this audit proposed.

**After the audit.** The spelling of formulas in `paper/report.md` was changed, because GitHub did not show them correctly. Another instance of Claude that did not write the comparison compared the report and the data with the audited version (digest 6476da7d48dac90d) on 24 December 2026. No number, word or meaning changed. The digest is now ad36a80fc0ed5555.

1. **Yes.** Title, authors, Hamiltonian, panels, units and signs are right. The correlations in all 119 panels of Fig. S6 agree with the release within 0.00004. The temperatures differ by more than two released errors in five data sets and by about one or less in 18. The printed ones change the mean deviations in Table 1 by at most 0.0011.
2. **Yes.** Measured, published and calculated values are kept apart.
3. **Yes.** Single determinants and real-time superpositions follow Eqs. (13) and (14), and the third approximation is named as an extension. The report states the spin axis, the sum over arrangements and the short evolution in real time.
4. **Yes.** The authors fitted only the temperature, and the report does not count this as agreement.
5. **Yes.** Separate code gives the numbers from `data/`, and the statements in words follow from them.
6. **Yes.** All theories use the same 238 values, temperatures and dopings, and every value is shown.
7. **Yes.** The numerical errors are stated, and the checks include cases that must fail.
8. **Yes.** All commands ran in a fresh environment. The figures and tables are identical, and the claim check passes.
9. **Yes.** `code/src/sectors.py` repeats the stored values for two atoms. Programs written for this audit reproduce the correlations of all four calculations for two to four atoms within $5\times10^{-6}$. For twelve atoms they reproduce the single determinants within $3\times10^{-5}$ and the real-time superpositions within $10^{-7}$. For eight atoms on eight sites they agree with the library on the spin-projected superpositions within $10^{-4}$.
10. **Yes.** The conclusions keep their conditions. The proof of the limit is right, and a minimization over Gaussian states reached the limit but did not pass it.

## Calculations of this audit

All use $U=6.5t$. Statistical errors are in parentheses.

- **Spin axis.** Nearest neighbours, twelve atoms on twelve sites, $T/t=0.69$. Single determinants give −0.127 along the axis and −0.025 perpendicular to it, real-time superpositions −0.119 and −0.028. The exact value is −0.124 in every direction. With eight atoms the perpendicular values of both are also less than half of the exact one.
- **Spins alone.** Mean correlation of diagonal neighbours with the Heisenberg exchange $J=4t^2/U$. Twelve sites exceed 256 sites by 17, 32, 52, 62 and 60% at $T/t=0.19$, 0.29, 0.40, 0.52 and 0.95, with errors below 1%.
- **Two diagonals.** Monte Carlo for the Hubbard model on the twelve sites at half filling. The correlation along $(1,-1)$ is 2.2(1), 2.7(1) and 3.8(5) times that along $(1,1)$ at $T/t=0.52$, 0.69 and 0.95.
- **Interpolation.** Monte Carlo on 8 × 8 sites at half filling and $T/t=0.69$ gives 0.119(2) for nearest and 0.026(1) for diagonal neighbours. The release has 0.130 and 0.035, which a straight line between $T/t=0.5$ and 1 reproduces. The temperatures 0.690 and 0.771 of the two affected data sets are too high by an estimated $0.05t$.
- **Longer evolution in real time.** Nearest neighbours. For twelve atoms on twelve sites at $T/t=0.245$, 20 determinants give −0.576 with times up to $1/t$ and −0.589 up to $4/t$ (exact −0.288). For eight atoms on eight sites at $T/t=0.25$, 20 determinants up to $1/t$ give −0.511 and 320 up to $16/t$ give −0.494 (exact −0.276).
- **Sum of the spin-projected superpositions.** Eight atoms on eight sites, $T/t=0.25$, nearest and diagonal neighbours. The program gives −0.279 and 0.214. The sum over all arrangements would give −0.266 and 0.192 (exact −0.276 and 0.217).
