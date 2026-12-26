# Audit

Passed, 24 December 2026. The audited version has the digest b6f3335b0a856ef3. An instance of Claude that did not write the comparison checked it against arXiv:2511.02125v3 (text, source and figures), the record 10.5281/zenodo.17483197 and separate programs. All corrections that the audit asked for are made. Not checked: the full runs on 16 sites with the pinned library, the values for 20 sites, and the cost of the runs.

**After the audit.** The spelling of formulas in `paper/report.md` was changed, because GitHub did not show them correctly. Another instance of Claude that did not write the comparison compared the report and the data with the audited version (digest b6f3335b0a856ef3) on 24 December 2026. No number, word or meaning changed. The digest is now bad7a1decc1cbe2a.

1. **Yes.** Title, version, panels, units and signs are right. Separate averages over the released shots give all raw values and errors, and `data/pair_map.csv` equals the released tables. The mitigated values are those of Fig. S19 and Table S4, and the factor 36/35 is stated. The nine exact values for 16 sites and the value 0.0173 for 36 sites before the pulse are read correctly.
2. **Yes.** Raw, mitigated, published exact and calculated values are kept apart. The report says that the device did not run the circuit without light.
3. **Yes.** Gates, order, angles, preparation and boundaries follow the released program. The signs in η pairing and the identity $2(d-e)$ are right. Fig. S24(h) confirms the hopping $+t$ after the pulse.
4. **Yes.** Nothing is fitted, and the estimate of the noise with one parameter is not counted as agreement.
5. **Yes.** All numbers agree with `data/`, and the statements in words follow from them, also at the later times.
6. **Yes.** The calculations use the same points and parameters, and the missing time of the circuits with three steps is explained.
7. **Yes.** Numerical errors are stated, and the tests can fail.
8. **Yes.** All documented commands except the full scan ran in a fresh environment. The figures, tables and extracted data are identical to the shipped files.
9. **Yes.** A separate program for eight sites agrees with `data/quspin_check.csv` within 2 × 10⁻¹². One for 16 sites agrees in double precision with the stored circuits with light, in two and in 12 steps, within 2 × 10⁻¹⁰ (4 × 4 lattice, periodic boundaries). It gives all eight values of Fig. S24 within 3 × 10⁻⁸. In single precision it agrees within 7 × 10⁻⁶, also for the field along $x$ and for one choice of boundaries on the tilted lattice.
10. **Yes.** The statements about the length of the time steps name the time for which they hold. The three observations that need the light are sound if the errors are random. The report states this condition, and the tests below support it.

## Tests of the argument about noise

Both tests use the circuit without light, directly after the pulse, averaged over the four choices of the boundaries. "Diagonals" is the sum of $P(1,1)$ and $P(1,-1)$.

| Errors in the circuit without light | Sites | Doublon density | Diagonals |
|---|---:|---:|---:|
| none | 8 | 0.165 | −0.015 |
| none | 16 | 0.160 | −0.014 |
| hopping angles 20% too large in both steps | 8 | 0.189 | −0.052 |
| the same | 16 | 0.200 | −0.030 |
| hopping angles 40% too large in both steps | 16 | 0.228 | −0.037 |
| random, 1% | 8 | 0.178 | −0.018(3) |
| random, 0.2% to 10% | 8 | 0.166 to 0.241 | −0.018(3) to −0.004(1) |
| *device, with light* | 36 | 0.2788(24) | −0.0565(74) |

For random errors, each mode suffers one of the errors $c+c^\dagger$, $i(c^\dagger-c)$ and $1-2n$ with the given probability after every half layer of hopping and every interaction. The values are means over at least 192 random histories. With light, 1% lowers the staggered sum from 0.366 to 0.263, close to the measured 0.266(25).

Random errors explain neither the density nor the diagonals. Wrong angles strengthen the diagonals. On eight sites 20% is enough for the measured value, but on 16 sites it gives only half of it. The largest value on 16 sites, −0.042, belongs to a 30% error in the first step alone. No test reaches the measured density.
