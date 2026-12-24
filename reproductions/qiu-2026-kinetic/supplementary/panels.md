# Panel by panel

This file adds the numbers behind Figs. 1 to 3 of `paper/report.md`. Panel names are those of arXiv:2612.33146v1. Temperatures and energies are in units of $t$ where no unit is given. The numbers come from the tables in `data/`.

## Temperature · Figs. 2A and S7

**Published:** The nearest-neighbour correlation of a 16 × 4 cylinder at $U/t=11.2$, $t'/t=0.14$ and $t''=0$ gives $T/t$ between 0.22 and 0.24 at half filling, 0.21 to 0.24 up to $\delta\approx0.17$ and 0.25 to 0.30 beyond. On the hole side it rises to 0.45 at $\delta=-0.28$. The paper states that these values are biased low, by about 0.015 at $|\delta|\approx0.09$ and possibly a few times more.

**Thermal equilibrium:** The torus gives $T/t=0.229(3)$ at half filling, 0.228(2) at $\delta=0.044$, 0.263(8) at 0.126, 0.358(16) at 0.201 and 0.43(2) at 0.283. The published values at these dopings are 0.226(3), 0.216(3), 0.210(10), 0.255(29) and 0.295(37). All 17 values on the hole side agree within 0.006. At $|\delta|\approx0.13$ the hole side is warmer by 0.12 in the paper and by 0.07 on the torus. At $|\delta|\approx0.28$ the torus gives 0.449(14) for holes and 0.430(23) for doublons, the same within the errors.

The omitted $t''$ explains between 0.007 and 0.018 of the difference for $\delta>0.12$ (column `T_without_second`). Most of it comes from the cylinder, whose correlation is too weak there. Samples on the 6 × 6 torus without $t''$ and without any fit give $-0.0624(8)$ at $T/t=0.286$ and $\delta=0.261$, against $-0.0503$ for the cylinder (`checks.py`). At $T/t=1/3$ and $\delta=0.257$ the values are $-0.0564(5)$ and $-0.0492$, and at $T/t=1/2$ and $\delta=0.304$ they are $-0.0369(3)$ and $-0.0345$.

**Mixture of Gaussian states:** At half filling the mixture gives half of the measured correlation, $-0.141$ against $-0.285(3)$. Away from half filling it gives less than half, and beyond $\delta\approx0.22$ the correlation vanishes within 0.003.

**Limits:** The slope of the correlation with temperature becomes small for $\delta>0.2$, so a small error of the measured correlation changes the temperature strongly there. The paper estimates that an 8 × 8 torus overestimates short-range correlations by 1 to 3 %. An overestimate of 3 % would lower our temperatures by 0.01 near half filling and by 0.02 beyond $|\delta|=0.2$.

## Two-point correlations · Fig. 2B–C

**Published:** $C^{(2)}(\sqrt2)$ decays faster with holes and $C^{(2)}(1)$ faster with doublons. $C^{(2)}(2)$ changes sign at $\delta_0=0.13(1)$ on the doublon side.

**Thermal equilibrium:** The decay of $C^{(2)}(\sqrt2)$ follows. That of $C^{(2)}(1)$ sets the temperature. The mean deviation is 0.005 for the diagonal neighbours and 0.0035 at distance two, with typical error bars of 0.002. The calculated $C^{(2)}(2)$ crosses zero at $\delta=0.130(2)$, and a change of the temperature by $0.01t$ moves the crossing by less than 0.001. On the hole side it stays positive and falls to $+0.003$ at $\delta=-0.28$, where the measured value is $-0.001(2)$.

**Mixture of Gaussian states:** Both correlations are too weak near half filling, with 0.091 against 0.140(3) for the diagonal neighbours and 0.071 against 0.093(3) at distance two. On the doublon side they decay too slowly. $C^{(2)}(\sqrt2)$ stays positive up to $\delta=0.31$, where the experiment is negative from $\delta=0.20$ on, and $C^{(2)}(2)$ does not change sign.

**Open:** Beyond $|\delta|=0.15$ the calculated diagonal correlation is higher than the measured one at all 13 settings, by 0.009 on average and by 3 to 7 standard errors. For doublons it changes sign at $\delta=0.27$, in the experiment at 0.19. For holes the sign changes at $-0.20$ and $-0.17$. The correlation at distance two is too high by 0.005 on average. The published cylinder deviates in the same direction, by 0.009 and 0.007.

## One dopant · Fig. 3C–F

**Published:** The bonds of the square around a dopant (**3C**) lose more of their antiparallel alignment next to a doublon. The bonds of the diamond (**3D**) shift more towards antiparallel next to a hole. The spins across a dopant (**3E**) are antiparallel, more strongly for a doublon. $E_{\mathcal S}/E_{\mathcal A}$ (**3F**) is larger for a doublon at every doping.

**Thermal equilibrium:** The order of holes and doublons follows in all four panels. The signs follow as well, except for **3C** at $\delta=-0.12$, where the experiment gives $+0.0030(15)$ and the calculation $-0.0068(2)$. The mean deviations are 0.005 (**3C**), 0.007 (**3D**), 0.010 (**3E**) and 0.07 (**3F**).

- **3C.** At $\delta=0.038$ the calculation gives $+0.072$ and the experiment $+0.050(2)$. For holes between $\delta=-0.08$ and $-0.20$ the measured bond is less antiparallel than the calculated one, by 0.005 to 0.010 or 4 to 7 standard errors. This is opposite to the deviations in 3D, 3E and 4D.
- **3D.** The first bin of doublons differs by 0.016 and the two outermost bins of holes by 0.015 and 0.010. The other bins agree within 0.008.
- **3E.** For doublons the calculation follows the experiment, with $-0.088(1)$ against $-0.075(2)$ at $\delta=0.081$. For holes it stays between $-0.006$ and $-0.022$, whereas the experiment gives values down to $-0.041(3)$.
- **3F.** The ratio around doublons rises to 1.55(1) at $\delta=0.038$, against 1.29(4). From $\delta=0.12$ on it agrees within two standard errors. Around holes it is too low near half filling, with 0.86(1) against 1.01(3) at $\delta=-0.03$.

**Mixture of Gaussian states:** The square bond (**3C**) follows the experiment with a mean deviation of 0.007. The diamond bond (**3D**) is too weak, with $-0.015$ against $-0.055(2)$ at $\delta=0.038$, and it is slightly positive around doublons from $\delta=0.08$ on. The antiparallel spins across a dopant (**3E**) are absent, with values between $-0.001$ and $+0.011$. The ratio in **3F** stays between 0.88 and 1.17, whereas the experiment gives 0.68 to 1.31.

**Open:** The difference between holes and doublons is larger than measured for **3C** up to $|\delta|=0.2$ and for **3E** up to 0.16, by 3 to 8 standard errors (`data/asymmetry.csv`). The spins across a hole are more antiparallel in the experiment than in thermal equilibrium. In the four bins from $\delta=-0.03$ to $-0.16$ the differences are 0.029, 0.019, 0.016 and 0.020. Recombination of 30 % of the virtual pairs would explain 0.007, 0.003, 0.002 and 0.001 of them. An error of 0.01 in the detection fidelity would explain 0.011, 0.004, 0.002 and 0.001. For doublons, recombination would move the first bin away from the measurement by 0.014. Lower temperatures do not explain the difference. A reduction by a quarter on the hole side, but not below $T/t=0.2$, would change the chi-square per point from 26 to 21, and that of the diagonal neighbours without a dopant from 7 to 60 (`data/temperature_scan.csv`). With other orders of the fit the two values after the reduction lie between 15 and 23 and between 39 and 69.

## Two dopants · Fig. 4C–D

**Published:** The bonds opposite an axial pair and the bond across a diagonal pair are more antiparallel for two holes than for two doublons.

**Thermal equilibrium:** The opposite bond (**4C**) follows the measured curve with a mean deviation of 0.012 at a typical error of 0.007. Ten of the 15 bins agree within two standard errors. The bond across a diagonal pair (**4D**) has the measured sign and doping dependence. For holes the calculation is less negative than the experiment by 0.01 to 0.04, for instance $-0.189(2)$ against $-0.226(9)$ at $\delta=-0.083$. For doublons it is more negative by 0.03 in the first two bins and agrees within about two standard errors from $\delta=0.12$ on.

**Mixture of Gaussian states:** The opposite bond (**4C**) follows the trend, but it is less negative or more positive than measured in every bin, by 0.01 to 0.08. The bond across a diagonal pair (**4D**) has the right sign and 18 to 41 % of the measured strength.

**Open:** The difference between two holes and two doublons on the bridging bond is between 0.4 and 0.7 of the measured one. Temperatures lower by a quarter on the hole side would reduce the chi-square per point there from 17 to 2. As for a single hole, the correlations without a dopant exclude them. The published curve at $T/t=0.25$ passes through the points for two holes with a mean deviation of 0.010, and so does the torus at this temperature, with 0.011. At the temperature of the experiment the deviation of the torus is 0.030.
