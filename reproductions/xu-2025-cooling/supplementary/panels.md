# Panel by panel

This file adds the numbers behind Figs. 1 to 3 of `paper/report.md`. Panel names are those of arXiv:2502.00095v2. Energies and temperatures are in units of $t$. Correlations are given with their sign, so they are negative for neighbours of opposite spin. Numbers in brackets are errors of the last digits, for our calculations the statistical error of eight chains. `code/figure-reproduction/checks.py` prints the numbers that are not in the tables.

## Map of all displacements · Fig. 3c

**Published:** The map shows the correlation for every displacement shorter than nine sites, without error bars. On the same site the product is 0.890, so 11% of the sites look empty. Extended Data Table 1 gives a detected density of singly occupied sites of 0.894(8). The average of the four nearest neighbours in the map is $-0.3582$, and Fig. 3d gives $-0.3563$. The squared staggered moment calculated from the map is 0.1654, and Fig. 3f gives 0.166. The three panels therefore agree with each other.

**Spins only:** The product on the same site is 1.

**Virtual hops:** The product on the same site is 0.864, so 14% of the sites look empty.

**Published simulation:** The authors determined $U$ by comparing the measured density of singly occupied sites with their simulation. This density is therefore no test of the simulation.

**Limits:** The paper gives an imaging fidelity of 99.4(6)%. It corrects the density for it when it calibrates $U$, but it does not mention a correction of the correlations. Missed atoms could explain at most about one of the 11%.

## Correlation against distance · Fig. 3d

**Published:** The panel has 36 distances. The nearest neighbours have $-0.3563(138)$ and the diagonal neighbours $+0.2350(160)$. The authors find agreement with their simulations for temperatures from 0 to 0.1.

**Spins only:** At $T=0.046$ the model gives $-0.4459(4)$ and $+0.2707(5)$. It is too strong at all distances and within the error bar at two of them, $\sqrt8$ and $\sqrt{18}$. At $T=0.15$ it gives $-0.4372(1)$ for nearest neighbours, which is still too strong by 5.9 error bars, and it agrees at 28 distances.

**Virtual hops:** At $T=0.046$ the theory gives $-0.3506(3)$ and $+0.2004(4)$. Outside the error bar are five distances up to $\sqrt{18}$, at which the theory is too weak (squared distances 2, 5, 8, 10 and 18), and five from six sites on, at which it is too strong (36, 50, 52, 61 and 65). The mean difference is $-0.020$ up to three sites, $-0.012$ between three and six sites, and $+0.017$ from six sites on.

**Published simulation:** Interpolated to $T=0.046$ it gives $-0.361$ and $+0.217$. It is outside the error bar at the squared distances 2, 36, 52 and 61. The differences of nearest and diagonal neighbours are 0.3 and 1.1 error bars.

**Open:** The diagonal correlation is too weak in the theory with virtual hops by 0.035, or 2.2 error bars. The simulation, which contains all orders in $t/U$, is higher by 0.017. The terms that the theory leaves out therefore explain about half of the difference. The other half is within about one error bar. At large distances the measured correlations fall faster than in all calculations. The mean of the correlations between $\sqrt{50}$ and $\sqrt{72}$ divided by the mean between three and five sites is 0.58 in the experiment, 0.72 in the simulation and 0.84 in both of our theories, for the distances of the published simulation.

## Structure factor · Fig. 3e

**Published:** The Fourier transform of the map has a sharp peak of 32.4 at $(\pi,\pi)$. The panel has no error bars, so the comparison is inconclusive.

**Spins only and virtual hops:** The same sum over all displacements shorter than nine sites gives 42.9 with spins only and 33.0 with virtual hops. Along the published cut the mean absolute differences are 0.92 and 0.31. The peak is the sum of all correlations with the sign of the antiferromagnetic pattern. It agrees with virtual hops because deviations of opposite sign at short and at large distances cancel, so it is no additional evidence.

**Limits:** The cut in the source data follows the diagonal of the 64 × 64 map and misses $(\pi,\pi)$ by one pixel. Its direction differs from the line that is drawn in the published panel.

## Staggered moment and temperature · Fig. 3f

**Published:** The squared staggered moment is 0.166(16). Compared with the simulation at $U=8.3$, it gives $T=0.046$ with an error interval from 0 to 0.102.

**Spins only:** The moment at $T=0.046$ is 0.1984(5), which is two error bars above the measured value. The model has the measured value at $T=0.150$. The ends of the error bar correspond to 0.125 and 0.168. At $T=0.15$ the published simulation has a moment of 0.120, below the measured value by 2.9 error bars.

**Virtual hops:** The moment at $T=0.046$ is 0.1530(4). Its largest value in the scan is 0.154, so the theory does not have the measured value at any temperature. It is within the error bar for $T<0.086$.

**Published simulation:** It defines the temperature. The result depends on the boundaries. For $T=0.1$ and $U=8$ the moment is 0.151 on 12 × 12 sites and 0.156 on 16 × 16 sites with open boundaries, but 0.173 and 0.168 with periodic boundaries. Periodic boundaries would therefore give a temperature near 0.1. The authors chose open boundaries, because the correlations at large distances are too strong in small periodic lattices.
