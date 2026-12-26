# Panel by panel

This file adds the numbers behind Figs. 1 to 3 of `paper/report.md`. Panel names are those of arXiv:2212.13983v2. Numbers in parentheses are standard errors of the last digits. For the calculation this is the statistical error alone. `code/figure-reproduction/checks.py` prints the numbers from the tables in `data/`.

## Averages over bonds · Fig. 2b

**Published:** The correlation of axial neighbours becomes weaker with frustration. The correlations of diagonal neighbours and at the displacement (2,1) change their sign. The paper also shows determinant quantum Monte Carlo at $U/t=9.5$ and $T/t$ between 0.35 and 0.4. It states that the first two lattices are colder than this.

| Displacement | $t'/t$ | Experiment | Fixed spin axis | Averaged mixture |
|---|---:|---:|---:|---:|
| (1,1) | 0.0265 | +0.1250(96) | +0.2762(21) | +0.0924(7) |
| (1,1) | 0.26 | +0.0952(82) | +0.1377(11) | +0.0459(4) |
| (1,1) | 0.57 | +0.0193(51) | +0.0450(5) | +0.0128(2) |
| (1,1) | 0.75 | −0.0277(54) | −0.0259(9) | −0.0132(3) |
| (1,1) | 0.97 | −0.1057(71) | −0.1199(6) | −0.0474(2) |
| (1,0) | 0.0265 | −0.2692(64) | −0.4000(17) | −0.1426(6) |
| (1,0) | 0.26 | −0.2356(50) | −0.2814(9) | −0.1039(3) |
| (1,0) | 0.57 | −0.1904(40) | −0.2309(5) | −0.0882(2) |
| (1,0) | 0.75 | −0.1685(55) | −0.2037(6) | −0.0787(2) |
| (1,0) | 0.97 | −0.1302(53) | −0.1355(3) | −0.0532(1) |
| (2,1) | 0.0265 | −0.0701(50) | −0.1881(24) | −0.0627(8) |
| (2,1) | 0.26 | −0.0462(58) | −0.0651(10) | −0.0217(3) |
| (2,1) | 0.57 | −0.0145(37) | −0.0084(5) | −0.0027(2) |
| (2,1) | 0.75 | +0.0135(50) | +0.0284(7) | +0.0096(2) |
| (2,1) | 0.97 | +0.0207(48) | +0.0472(4) | +0.0160(1) |

**Fixed spin axis:** Axial neighbours are correlated too strongly on all five lattices. The excess falls from 0.131 on the first lattice to 0.046, 0.040, 0.035 and 0.005. Diagonal neighbours are too parallel on the first three lattices, by 0.151, 0.043 and 0.026. The value at $t'/t=0.75$ agrees with the experiment, and at 0.97 the spins are too antiparallel by 0.014. The correlation at (2,1) is too strong on every lattice except the one with $t'/t=0.57$.

**Averaged mixture:** Axial neighbours have 53, 44, 46, 47 and 41% of the measured correlation, and diagonal neighbours 74, 48, 66, 48 and 45%. At (2,1) the last two values lie within the error bar. The first one is also close to the experiment, but the periodic boundaries raise it (`supplementary/derivations.md`).

For axial and diagonal neighbours the measured value lies between the two versions of the mixture in nine of ten cases. The exception is the diagonal at $t'/t=0.75$, where the mixture with a fixed axis agrees with the experiment.

**Position of the change of sign:** A straight line between the two neighbouring lattices puts the change of sign along the diagonal at $t'/t=0.64$ in the experiment, at 0.68 with a fixed axis and at 0.66 in the averaged mixture. For (2,1) the positions are 0.66, 0.61 and 0.61. The error bars of the correlations shift the two measured positions by 0.014 and 0.020, and the paper gives $t'/t$ itself with an uncertainty of 0.03. Together these uncertainties amount to 0.03, so all differences between theory and experiment are smaller than two standard errors.

## Maps · Fig. 2a

**Published:** The paper shows maps for four of the five lattices. Each has 37 sites. Two opposite displacements are the same measurement, which leaves 18 values and the central site.

**Both versions of the mixture:** The pattern agrees with the experiment. The table describes every calculated map as a multiple of the measured one. It leaves out the axial neighbours, which set the temperature and are discussed above. The correlation coefficient between the calculated and the measured values is at least 0.94 for every map.

| $t'/t$ | Fixed spin axis | Averaged mixture |
|---|---:|---:|
| 0.0265 | 2.65 | 0.88 |
| 0.57 | 1.45 | 0.48 |
| 0.75 | 1.86 | 0.65 |
| 0.97 | 1.36 | 0.52 |

With a fixed axis the mean deviation is 1.95, 0.57, 1.12 and 1.04 times the mean size of the measured correlations. On a large lattice the first ratio would be about 1.3 (`supplementary/derivations.md`). A theory without any correlation has the ratio one. For the averaged mixture the ratios are 0.22, 0.59, 0.45 and 0.52. On the first lattice the averaged mixture is close to the experiment partly because the periodic boundaries raise its correlations (`supplementary/derivations.md`).

**Decay with the distance:** The table gives the strength of the correlation on the first lattice, averaged over all displacements of the map with the same length. Between neighbours and the largest distance the measured correlation falls by a factor of 13, and in both versions of the mixture it falls by a factor of about 4.

| Distance | Experiment | Fixed spin axis | Averaged mixture |
|---:|---:|---:|---:|
| 1.00 | 0.2599(28) | 0.4000 | 0.1426 |
| 1.41 | 0.1196(31) | 0.2754 | 0.0921 |
| 2.00 | 0.0869(31) | 0.2171 | 0.0725 |
| 2.24 | 0.0688(21) | 0.1875 | 0.0625 |
| 2.83 | 0.0451(45) | 0.1490 | 0.0497 |
| 3.00 | 0.0413(31) | 0.1505 | 0.0502 |
| 3.16 | 0.0345(32) | 0.1407 | 0.0469 |
| 3.61 | 0.0250(32) | 0.1228 | 0.0409 |
| 4.24 | 0.0196(48) | 0.1080 | 0.0360 |

**Two axes of the lattice:** The two axial hoppings of the experiment are not equal, and the correlations along them differ. They are $-0.226$ and $-0.294$ on the first lattice, $-0.162$ and $-0.208$ at $t'/t=0.57$, $-0.145$ and $-0.180$ at 0.75, and $-0.103$ and $-0.132$ at 0.97. The calculation has equal hoppings and one value for both.

**Central site:** This value is the fraction of singly occupied sites. The mixture gives 0.942, 0.917, 0.910 and 0.919 on the four lattices, and the experiment 0.914(4), 0.894(5), 0.900(5) and 0.890(4). We leave it out of Table 1, because it is not a correlation between two spins. Errors of the detection and sites without an atom may lower the measured values. We have not examined this.

## Structure factor · Fig. 2c–d

**Published:** The peak at M becomes broader with $t'$ and splits into two peaks at K and K′. Figure 2c of the paper shows the structure factor in the whole zone. It contains the same information as the maps, and we do not draw it.

The columns for the experiment and the simulation are those of Fig. 2d of the paper.

| $t'/t$ | Momentum | Experiment | Published simulation | Fixed spin axis | Averaged mixture |
|---|---|---:|---:|---:|---:|
| 0.0265 | M | 5.13(7) | 4.82 to 4.91 | 11.47(16) | 4.49(5) |
| 0.0265 | Γ | 0.27(7) | 0.24 to 0.33 | 0.28 | 0.69 |
| 0.97 | largest value | 1.36(2) | 1.41 to 1.45 | 1.69 | 1.20 |
| 0.97 | M | 1.21(2) | 1.17 to 1.24 | 1.21 | 1.03 |
| 0.97 | Γ | 0.30(2) | 0.30 to 0.37 | 0.38 | 0.69 |

**Published simulation:** It is the closest of the three theories on both lattices. The published curve lies slightly below the measured peak on the first lattice and slightly above those on the last. The first comparison is not exact, because the two sums do not contain the same displacements. With the 37 displacements of the maps for both, the simulation is about 6% above the experiment on the first lattice (`supplementary/audit.md`).

**Fixed spin axis:** The peak is more than twice as high as measured on the first lattice and 24% too high on the last. The values at Γ are close to the experiment, because along its axis the mixture suppresses the fluctuations of the total spin.

**Averaged mixture:** The peak is 12% too low on the first lattice and 12% too low on the last. At Γ the mixture has 2.5 and 2.3 times the measured value.

**Limits:** The published errors assume that the values at different displacements are independent (`supplementary/checks.md`). A periodic lattice of 8 × 8 sites does not contain the momentum K. Between its own momenta the calculated curve is an interpolation.
