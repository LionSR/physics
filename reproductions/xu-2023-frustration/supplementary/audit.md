# Audit

Passed, 24 December 2026. An instance of Claude that did not write the comparison checked this version (digest df8492da0ccdaccc) against both arXiv versions of the paper (text, source and vector graphics), arXiv:2611.19313v1, the tables and separate programs. Not checked: the full sampling, and the journal article with its Methods, Extended Data Tables and source file, because its server did not respond.

**Earlier rounds.** In the first round the report counted the signs of axial neighbours as agreement, called a single drop of the deviation a trend, and left out the error from the small lattice, one input of the Ising magnet and the published simulation. The licence covered measured values. In the second round the rule for the published points had the wrong windows, and the agreement of the simulation was stated too strongly. In the third round one sentence did not say that the simulated maps agree within the error bars only with the averages over bonds. All of this has been corrected.

**After the audit.** The spelling of formulas in `paper/report.md` was changed, because GitHub did not show them correctly. Another instance of Claude that did not write the comparison compared the report and the data with the audited version (digest df8492da0ccdaccc) on 24 December 2026. No number, word or meaning changed. The digest is now bc52f94af5ba4689.

1. **Yes.** Paper, version, panels, units and normalization are right. A separate reading of the vector graphics agrees with the 72 values of the maps, the 15 averages over bonds, and the points, error bars and simulation in `data/published_cuts.csv` (within 0.0002). `figure2d.py` gives this table byte by byte from a new download.

2. **Yes.** Captions, column names and `LICENSE` separate measured, published and calculated values.

3. **Yes.** Hamiltonian, parameters, temperatures, weights, the average over the spin axis, both inputs of the Ising magnet and the published simulation are described correctly.

4. **Yes.** Axial neighbours are not counted as agreement, and the threshold for small values is marked as inferred. The report calls the last lattice a weaker test of the simulation, because the site itself and its axial neighbours make up most of the peak (84%).

5. **Yes.** Table 1 and the other numbers agree with `data/`. The 33 published points of each lattice follow from the maps within 0.00005 by the rule in the report.

6. **Yes.** All theories are compared at the parameters of Table 2, the mixture at all 91 measured values and the simulation at all 33 published points of both lattices. The audit also read the simulated maps of version 1 (Fig. S4a, 37 displacements on four lattices, the same parameters) from their colours, within about 2%. It inferred the scale of the colours from the ticks. The images in Fig. S4b give the same correlations within 0.002, or 0.005 for axial neighbours. For diagonal neighbours (1,1) the simulation has 0.131, 0.020, −0.031 and −0.107. This is at most 0.7 error bars away from the averages over bonds in Fig. 1, but 2.6, 1.2, 1.9 and 2.4 error bars from the measured maps. Over the 16 pairs of each map without axial neighbours, the mean deviations from the measured maps are 0.0064, 0.0056, 0.0048 and 0.0050. Summed over the same 37 displacements, the simulated peak of the first lattice is 6% higher than the measured one. The colour of the central site is saturated, so this number uses the value of the mixture, 0.942. With the measured 0.914 it is 5%.

7. **Yes.** The numerical errors are stated, and the checks fail when a point, an error bar or the band is changed. The Ising magnet of the first lattice was simulated on 32 × 32 sites with the exchange energies of the folder (statistical errors at most 0.0005). Its correlations are weaker than on 8 × 8 sites, by 0.02 at (1,1) and by up to 0.05 at (3,3). With this change, the mean deviation of the mixture with a fixed axis over the 16 pairs of the map falls from 0.117 to 0.079, or from 1.95 to 1.32 times the mean size of the correlations. That of the averaged mixture changes from 0.013 to 0.014.

8. **Yes.** In a fresh environment all commands for figures, tables and checks ran and gave the shipped files. A short sampling run gave the same tables as the program before its last changes. `measurements.py` needs the file of the journal and was not run.

9. **Yes.** Separate programs reproduce Table 1, the structure factors and the fits of the Ising magnet. The first round also confirmed the evolution of the determinants and, on 4 × 2 sites, the sampling.

10. **Yes.** The report says that the simulation is much better than the mixture, but not within the error bars everywhere. At 14 and 8 of the 33 points the experiment lies more than two error bars outside the band. The explanations of the deviations are marked as interpretation.
