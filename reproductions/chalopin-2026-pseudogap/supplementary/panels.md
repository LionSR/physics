# Panel by panel

This file adds the numbers behind Table 1 and Figs. 1 and 2 of `paper/report.md`. `code/figure-reproduction/checks.py` prints them from the tables in `data/`. The limit of Fig. 3 has its own file, `supplementary/bound.md`. Temperatures are in units of $t$. The staggered correlation is $-C(1)$ or $+C(\sqrt2)$. It is positive for antiferromagnetic order.

## All data sets · Figs. 2a and S6 of the paper

**Published:** Figure S6 of the paper shows the correlation against the distance for all 119 data sets, and Fig. 2a shows eight of them. The curves are the Monte Carlo results that were fitted to the data through the temperature. At the shortest distance they lie within the error bar in 110 data sets, and at the second one in 65.

![Eight panels with the difference between calculated and measured correlation against temperature, for two distances and four theories. The exact solution and the spin-projected superpositions stay within 0.07, the other two theories deviate by up to 0.4 at low temperature.](figs1.png)

**Figure S1. Calculated minus measured staggered correlation for all 119 data sets.** Positive values mean that the calculated antiferromagnetic correlation is stronger than the measured one. The bars are the errors of the measurement. The two columns on the right have a larger vertical range.

**Exact solution:** The effect of the small lattice is the difference between the exact solution and the published Monte Carlo at the same temperature and doping. The ratio of their mean correlations is 1.00 for nearest and 1.54 for diagonal neighbours at dopings below 3%, and 0.94 and 1.53 between 3 and 14%. Beyond 14% it is 0.83 for nearest neighbours, and the diagonal correlation is close to zero in both. In two data sets, at half filling and $T/t=0.690$ and 0.771, the ratio on the diagonal is only about 1.35, whereas it is between 1.6 and 1.7 in the others near half filling above $T/t=0.44$. The reason is the linear interpolation of the published calculation. A Monte Carlo calculation for the audit gives 0.119(2) and 0.026(1) for the two distances at $T/t=0.69$, where the released curve has 0.130 and 0.035 (`supplementary/audit.md`). The published temperatures of these two data sets are therefore too high, by about $0.05t$ according to the audit. The averages near half filling change by less than 1%. Compared with the experiment, the diagonal correlation is too strong in all 26 data sets with a doping below 3% and outside the error bar in 25 of them. The mean ratio is 1.56.

**Spin-projected superpositions:** They never differ from the exact solution by more than 0.014 for nearest and 0.026 for diagonal neighbours. The mean error is 0.009 below $T/t=0.5$ and 0.008 above.

**Real-time superpositions:** The mean error is 0.100 below $T/t=0.5$ and 0.006 above, where they are the best of the three approximations. As for the single determinants, this is the correlation along the spin axis of the starting arrangements. The largest errors are 0.30 for nearest and 0.35 for diagonal neighbours.

**Single determinants:** The mean error is 0.106 below $T/t=0.5$ and 0.010 above. The largest errors are 0.32 and 0.37. The correlation is measured along the spin axis of the starting arrangements. At half filling, a similar mixture for 8 × 8 sites at $U=11.2t$, which belongs to the [comparison with Qiu et al.](https://github.com/LionSR/physics/blob/main/reproductions/qiu-2026-kinetic/code/src/README.md), has a correlation of nearest neighbours of $-0.41$ along this axis and $-0.01$ perpendicular to it. There the average over all directions is not too strong but too weak, by one half.

**Open:** At dopings above 19% the measured diagonal correlation lies below the published Monte Carlo in 24 of 25 data sets, by 0.011 or 2.5 combined errors on average. The mean deviation is 0.0095 below $T/t=0.5$ and 0.0130 above. It is not an effect of twelve sites, because the published calculation has 10 × 10 sites. Thermal equilibrium on 8 × 8 sites deviates from the measurement of Qiu et al. in the same direction and by a similar amount.

### Data sets of Fig. 2a

The tables contain the staggered correlations. The number in parentheses is the error of the last digits. Monte Carlo is the published calculation, and the last four columns are the calculations on twelve sites.

**Nearest neighbours**

| $T/t$ | Doping | Experiment | Monte Carlo | Exact | Spin-projected | Real-time | Single |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.253 | −0.148 | 0.1518(27) | 0.1496 | 0.1333 | 0.1358 | 0.2168 | 0.1883 |
| 0.264 | −0.073 | 0.1935(57) | 0.1970 | 0.1906 | 0.1939 | 0.3313 | 0.3350 |
| 0.288 | −0.001 | 0.2472(94) | 0.2476 | 0.2608 | 0.2626 | 0.4613 | 0.4978 |
| 0.424 | +0.150 | 0.1258(46) | 0.1242 | 0.1048 | 0.0972 | 0.1192 | 0.1108 |
| 0.406 | −0.073 | 0.1534(72) | 0.1601 | 0.1491 | 0.1392 | 0.1829 | 0.1919 |
| 0.403 | −0.002 | 0.1937(50) | 0.1971 | 0.1991 | 0.1885 | 0.2586 | 0.2887 |
| 0.560 | +0.075 | 0.1298(52) | 0.1283 | 0.1161 | 0.1062 | 0.1184 | 0.1219 |
| 0.521 | −0.000 | 0.1539(59) | 0.1584 | 0.1537 | 0.1437 | 0.1675 | 0.1837 |

**Diagonal neighbours**

| $T/t$ | Doping | Experiment | Monte Carlo | Exact | Spin-projected | Real-time | Single |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.253 | −0.148 | 0.0336(32) | 0.0319 | 0.0463 | 0.0482 | 0.1593 | 0.1550 |
| 0.264 | −0.073 | 0.0719(20) | 0.0730 | 0.1075 | 0.1029 | 0.2773 | 0.2952 |
| 0.288 | −0.001 | 0.1161(24) | 0.1169 | 0.1771 | 0.1662 | 0.4028 | 0.4417 |
| 0.424 | +0.150 | 0.0167(33) | 0.0226 | 0.0344 | 0.0253 | 0.0614 | 0.0672 |
| 0.406 | −0.073 | 0.0472(34) | 0.0480 | 0.0777 | 0.0580 | 0.1178 | 0.1371 |
| 0.403 | −0.002 | 0.0751(27) | 0.0760 | 0.1223 | 0.0961 | 0.1828 | 0.2157 |
| 0.560 | +0.075 | 0.0255(26) | 0.0303 | 0.0503 | 0.0354 | 0.0573 | 0.0686 |
| 0.521 | −0.000 | 0.0495(37) | 0.0486 | 0.0810 | 0.0598 | 0.0942 | 0.1145 |

### Mean values by doping

The data sets are grouped to the nearest multiple of 5%, for holes and doublons together. The third column is the mean measured staggered correlation. The columns after it are mean differences, calculated minus measured.

**Nearest neighbours**

| Doping | Data sets | Experiment | Monte Carlo | Exact | Spin-projected | Real-time | Single |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0% | 24 | +0.194 | +0.001 | +0.002 | −0.002 | +0.106 | +0.127 |
| 5% | 27 | +0.177 | +0.003 | −0.003 | −0.006 | +0.088 | +0.098 |
| 10% | 23 | +0.142 | +0.001 | −0.012 | −0.015 | +0.043 | +0.037 |
| 15% | 18 | +0.130 | 0.000 | −0.021 | −0.024 | +0.019 | 0.000 |
| 20% | 12 | +0.094 | 0.000 | −0.015 | −0.022 | −0.009 | −0.022 |
| 25% | 10 | +0.090 | +0.001 | −0.015 | −0.021 | −0.004 | −0.023 |
| 30% | 5 | +0.081 | +0.002 | −0.013 | −0.019 | −0.008 | −0.025 |

**Diagonal neighbours**

| Doping | Data sets | Experiment | Monte Carlo | Exact | Spin-projected | Real-time | Single |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0% | 24 | +0.077 | 0.000 | +0.041 | +0.027 | +0.159 | +0.185 |
| 5% | 27 | +0.063 | +0.001 | +0.035 | +0.023 | +0.143 | +0.162 |
| 10% | 23 | +0.038 | −0.001 | +0.019 | +0.012 | +0.092 | +0.099 |
| 15% | 18 | +0.022 | +0.004 | +0.011 | +0.009 | +0.072 | +0.069 |
| 20% | 12 | −0.001 | +0.009 | +0.012 | +0.010 | +0.035 | +0.033 |
| 25% | 10 | −0.013 | +0.013 | +0.008 | +0.012 | +0.044 | +0.036 |
| 30% | 5 | −0.019 | +0.012 | 0.000 | +0.008 | +0.035 | +0.025 |

## A temperature for every theory

In Fig. 2b of the report the temperature drops out. The same test with numbers lets every theory choose the temperature at which it has the measured correlation of nearest neighbours, and then compares the diagonal neighbours.

| Theory | Own over published temperature | Diagonal, calculated over measured |
|---|---:|---:|
| Exact, twelve sites | 1.04 (0.99 to 1.13) | 1.58 |
| Spin-projected superpositions | 1.01 (0.92 to 1.18) | 1.38 |
| Real-time superpositions | 1.35 (1.07 to 1.75) | 1.64 |
| Single determinants | 1.43 (1.12 to 1.86) | 1.73 |

The first number is the mean over the 19 data sets with a doping below 3% and $T/t<0.5$, with the smallest and the largest value in parentheses. The second is the mean over all 26 data sets with a doping below 3%. In all of them the diagonal correlation is too strong for every theory. At their own temperatures the real-time superpositions and the single determinants differ little from the exact solution, although their errors at the published temperature are large.

At larger doping some measured correlations of nearest neighbours are stronger than a theory can reach at any temperature in `data/canonical.csv.gz`. This happens in 18 data sets for the exact solution, 12 for the spin-projected superpositions and 5 for the single determinants. All of them contain holes, with dopings of about 10% or more, and have $T/t\le0.33$.

## Published tensor network · Fig. 2b of the paper

**Published:** The paper also contains a tensor-network calculation (minimally entangled typical thermal states) on a cylinder of 32 × 4 sites. The release has it for one setting, $T/t=0.24$ and a doping of 7.5%, and for distances along the axes only. For nearest neighbours it gives $-0.197(6)$.

**Exact solution:** Two data sets are close to this setting. At $T/t=0.243$ and $\delta=-0.074$ the experiment gives $-0.204(10)$ and the exact solution $-0.198$. At $T/t=0.247$ and $\delta=+0.072$ the values are $-0.202(12)$ and $-0.198$. All these numbers agree. The tensor network has no value for diagonal neighbours, where twelve sites fail.
