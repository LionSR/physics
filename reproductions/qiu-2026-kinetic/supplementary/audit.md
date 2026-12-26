# Audit

Passed, 24 December 2026. An instance of Claude that did not write the comparison checked this version against arXiv:2612.33146v1 (text, source and vector graphics), arXiv:2611.19313v1, the tables and the code. Not checked: the raw samples, the effect of equal weights for the boundary conditions, the statement that the pinned sampler gives the same tables, and the computing costs.

**Earlier rounds.** In the first round the tables, figures and programs were right, but several sentences were not. The report said that the spins next to a hole are more antiparallel than in equilibrium, which is wrong for the square bond (3C). It claimed a general upper limit for antiferromagnetic correlations, whereas the proof limits a combination of two distances. It said that the published tensor network has a single temperature, that it agrees with this work for holes in general, and that the authors announced their snapshots. One supplementary sentence counted the panel that sets the temperature as agreement. Some error bars and conditions were missing. The second round found two errors in the corrected text, both of which came from suggestions of this audit: a wrong count of settings, and an inequality without its condition. All of this has been corrected.

**After the audit.** The spelling of formulas in `paper/report.md` was changed, because GitHub did not show them correctly. Another instance of Claude that did not write the comparison compared the report and the data with the audited version (digest 0de14a2620997dbf) on 24 December 2026. No number, word or meaning changed. The digest is now d950a5455305c653.

1. **Yes.** All 192 markers of panels 2A to 4D and the 34 published temperatures agree with the vector graphics within 0.00002, and so do the error bars.
2. **Yes.** Captions and column names separate measured, published and calculated values.
3. **Yes.** The Hamiltonian, the parameters, the temperatures and the approximations of the three theories are stated and right. For the tensor network, the table in `README.md` names only the range of the bands in Fig. 1. Fig. 3 also shows published calculations at 0.35t and 0.5t.
4. **Yes.** Panel 2A sets the temperature of every setting and is not counted as agreement.
5. **Yes.** The main numbers were recomputed from `data/` with separate code, and the statements in words follow from them. For 12 of the 34 settings the lattice correction is extrapolated from higher temperatures. In panels 2B and 2C it is at most 0.0072 there.
6. **Yes.** Table 1 names the different temperatures, and Fig. 1 shows the published bands.
7. **Yes.** The errors are given, and the checks can fail. Without the extrapolation in the time step, for example, the chi-square per value is 9.3 and 129.
8. **Yes.** With the pinned packages the three figures and four tables are byte-identical, Table 1 is equal, and the claim check passes.
9. **Yes.** Programs written for this audit reproduce the 264 values of the exact diagonalization and, within 1.7 standard errors, 17 stored quantities of the mixture at δ = -0.125. New samples of one point of thermal equilibrium agree in 38 quantities within 2.2 standard errors.
10. **Yes.** The conclusions and limits follow from the evidence, and the report says which deviations have no known cause. The proof of the inequality is in another note of this repository. Its steps were followed and its program was run. A separate minimization over Slater determinants on a disk with a radius of 6.5 sites reached -0.179, above the limit of -0.187.
