# Checks with their numbers

All numbers come from `code/figure-reproduction/checks.py` and `code/figure-reproduction/table01_excess.py`, unless the text names another source. The excess is the measured correlation minus the approximate simulation, with the sign of Fig. 1 of the [report](../paper/report.md).

## Doping

**Conversion.** The published dopings of the six clouds in the smallest disk follow from the measured share of sites with one atom to within 0.0002. For the larger disks the journal gives the dopings with three digits, and our values agree to within 0.0006.

**Shift that would remove the excess.** The same shift is applied to the doping of all six clouds until the mean excess vanishes. The brackets give the shifts that leave plus or minus one standard error of the mean excess.

| Radius of the disk | Distance 1 | √2 | 2 | √5 |
|---:|---:|---:|---:|---:|
| 3 | −0.008 (−0.015 to −0.000) | −0.032 (−0.042 to −0.023) | −0.030 (−0.039 to −0.020) | −0.016 (−0.023 to −0.008) |
| 4 | −0.002 (−0.009 to 0.004) | −0.028 (−0.035 to −0.021) | −0.025 (−0.033 to −0.018) | −0.018 (−0.024 to −0.013) |
| 5 | −0.005 (−0.009 to 0.000) | −0.031 (−0.036 to −0.026) | −0.027 (−0.032 to −0.022) | −0.021 (−0.026 to −0.016) |

With the shifts for the distances √2 and 2, the correlation of nearest neighbours in the experiment would be too weak by 3.2 and 2.9 times the error in the smallest disk, and by 5.8 and 4.9 times in the largest one.

**Camera.** The camera reads a site correctly with a probability of 0.994(6). This error is common to all clouds and is not contained in the error bars of the report. The table gives the mean excess in the smallest disk at both ends of this interval.

| Probability | Distance 1 | √2 | 2 | √5 |
|---:|---:|---:|---:|---:|
| 0.988 | +0.002 | +0.028 | +0.024 | +0.010 |
| 0.994 | +0.008 | +0.035 | +0.031 | +0.016 |
| 1.000 | +0.013 | +0.041 | +0.037 | +0.021 |

The next table shows the mean excess divided by its error. The first number has the error of Table 1 of the report, and the second one also contains the uncertainty of the camera. The journal does not say whether the errors of the warmer atoms contain this uncertainty. The last row holds if they do not.

| | Distance 1 | √2 | 2 | √5 |
|---|---:|---:|---:|---:|
| Disk with radius 3 | 1.0, 0.8 | 3.9, 3.2 | 3.4, 2.8 | 2.0, 1.6 |
| Disk with radius 5 | 0.9, 0.6 | 6.2, 4.1 | 5.3, 3.6 | 3.8, 2.7 |
| Warmer atoms, $T=0.264(4)t$ | 1.4, 0.9 | 4.8, 3.3 | 4.2, 3.2 | 5.5, 4.1 |

**Doping that varies between images.** The journal gives the standard error of the density for three disks that contain each other. If the doping of the whole cloud changed from image to image, a part of the variance of a single image would not shrink with the size of the disk. For every cloud we fit the variance by a constant plus a term proportional to the inverse number of sites. The mean of the six constants is −0.00001(119), so there is no sign of such a variation. At one standard error above zero the share of sites with one atom would vary by 0.035. This would raise the approximate correlations by 0.002, 0.003, 0.003 and 0.005 at the four distances. Beyond nearest neighbours this is 9%, 11% and 30% of the mean excess. The test assumes that every image contributes to the density. If only a part of them does, the limit becomes stricter.

**Clouds with a low doping.** Two of the six clouds have dopings of 3% and 4%, below those of the series expansion. The mean excess of the other four is +0.007(8), +0.035(9), +0.031(9) and +0.017(8) at the four distances.

## Approximate and exact simulation

At half filling both methods are exact. The published exact simulation at $T=0.25t$ has 8 × 8 sites, and its lowest doping is 0.0051. The approximate one has 12 × 12 sites and a point at half filling. The first minus the second is −0.0083(14), −0.0006(13), +0.0020(8) and +0.0012(18) at the four distances. This contains the effects of the lattice size and of the small doping. For the ground state the approximate simulation (no edge) minus the published exact values for 12 × 12 sites with an edge is −0.009(3), −0.003(4), +0.014(4) and +0.004(2), which contains the effect of the edge. At $T=0.33t$ both simulations have 12 × 12 sites, and the authors found no difference between 8 × 8 and 12 × 12 sites at this temperature.

The table gives the exact simulation at $T=0.25t$ minus the approximate one for every doping between 5% and 25%.

| Doping | Distance 1 | √2 | 2 | √5 |
|---:|---:|---:|---:|---:|
| 5.7% | +0.000(3) | +0.010(5) | +0.010(3) | +0.011(5) |
| 9.4% | +0.003(3) | +0.022(6) | +0.018(4) | +0.009(5) |
| 13.5% | −0.006(4) | +0.019(9) | −0.005(10) | +0.004(10) |
| 17.7% | −0.009(6) | +0.014(11) | +0.012(12) | +0.005(10) |
| 21.7% | −0.003(6) | +0.016(12) | −0.010(13) | −0.001(10) |

Table 1 of the report contains the mean of the first four rows, −0.003(3), +0.016(4), +0.009(5) and +0.007(4), because the dopings of the clouds end at 21%. The mean of all five rows is −0.003(2), +0.016(4), +0.005(5) and +0.005(4).

**Warmer atoms.** The measurements at $T=0.264(4)t$ and $T=0.332(7)t$ were made at $U=8.2(2)t$, and the simulations have $U=8t$. We interpolate both simulations between $T=0.25t$ and $T=0.33t$, and compare the second measurement with those at $T=0.33t$. Each measurement has three published dopings between 5% and 16%. The measurement minus the exact simulation is on average +0.008(4), +0.005(5), +0.005(5) and +0.008(4) at the lower temperature. At the higher one it is −0.005(4), −0.005(4), −0.005(6) and, without a published error, +0.004. The mean excess of the cold atoms in the smallest disk is larger than that at $T=0.332(7)t$, by 3.5 times the error of the difference at the distance √2, 3.1 times at the distance 2 and 1.5 times at √5. The last number leaves out the missing error.

**Series expansion.** The table gives the published values minus the approximate simulation at the same doping and temperature. The approximate simulation has 12 × 12 sites and the series an infinite lattice.

| Temperature $T/t$ | Doping | Distance 1 | √2 |
|---:|---:|---:|---:|
| 0.1 | 9.8% | +0.009(21) | +0.056(17) |
| 0.1 | 14.1% | −0.006(8) | +0.028(10) |
| 0.1 | 21.0% | −0.005(11) | +0.027(8) |
| 0.15 | 10.0% |  | +0.082(18) |
| 0.25 | 8.6% | −0.000(8) | +0.018(4) |
| 0.25 | 17.4% | −0.011(5) | +0.019(2) |
| 0.25 | 26.6% | −0.003(5) | +0.011(5) |

At the distance √2 and a doping of about 10%, the excess at $T=0.15t$ is larger than that at $T=0.25t$ by 3.6 times the error of the difference. At $T=0.25t$ the series minus the exact simulation is −0.003(8), −0.002(7) and −0.002(6) between nearest neighbours and −0.002(6), +0.005(11) and −0.001(9) at the distance √2, in the order of the dopings. For a comparison with the experiment we join its three points at $T=0.1t$ by straight lines. For the four clouds with a doping of 9.7% and more, the measurement minus the series is +0.022(32), +0.006(24), +0.007(15) and +0.017(18) between nearest neighbours and −0.014(35), +0.001(26), −0.003(18) and +0.005(18) at the distance √2.

**Sum over the distances.** The structure factor at the wave vector $(\pi,\pi)$ is the sum of the correlation over all distances with alternating sign. In the infinite lattice a site has four neighbours at each of the distances 1, √2 and 2 and eight at the distance √5. The site itself contributes the share of sites with one atom. The table compares the parts of this sum. The errors are combined as if those of different distances were independent.

| | Temperature $T/t$ | Doping | Site itself, 1 and √2 | 2 and √5 | All distances |
|---|---:|---:|---:|---:|---:|
| Series expansion | 0.1 | 9.8% | 2.24(10) |  | 2.15(24) |
| Approximate simulation | 0.1 | 9.8% | 1.98(1) | 0.63(2) |  |
| Experiment, disk with radius 3 | 0 to 0.1 | 9.7% | 2.27(12) | 1.08(19) |  |
| Experiment, disk with radius 3 | 0 to 0.1 | 11.1% | 2.11(8) | 0.96(13) |  |

In the series, all distances beyond √2 must therefore contribute −0.1(3) together. If the approximate simulation is right at the distances 2 and √5, those beyond √5 must contribute −0.7(3), and −1.2(3) if the cloud with a doping of 9.7% is right.

The figure of Currie et al. does not give the doping of the last column, and their text names about 10%. A comparison at $T=0.25t$ supports this. Their sum is 2.49(18) there. In the exact simulation the site itself and the distances up to √5 contribute 2.21 at a doping of 10%, but only 1.56 at 17.6%, which is the doping that the figure names for $U=6t$.

**Longer distances in the largest disk.** The table describes the correlations beyond √5 in the disk with a radius of five sites, with the sign of Fig. 1. The mean runs over all pairs of sites. The published distances show that the centre of the disk is not a site, and we use a disk of 81 sites that has exactly these distances. The brackets contain two errors of the last digits. The first one holds if the errors of different distances are independent, and the second one if they are fully correlated. "Negative" counts the distances with a negative value. The magnetization in the last column is explained below.

| Doping | Mean from √8 to 7 | Negative | Mean beyond 7 | Negative | Magnetization |
|---:|---:|---:|---:|---:|---:|
| 3.5% | +0.113(4 to 15) | 0 of 19 | +0.066(5 to 18) | 0 of 19 | 10.7(2 to 12) |
| 6.6% | +0.065(3 to 11) | 0 of 19 | +0.034(4 to 13) | 3 of 19 | 7.1(2 to 9) |
| 11.8% | +0.030(3 to 11) | 1 of 19 | +0.010(4 to 15) | 5 of 19 | 4.2(2 to 9) |
| 14.3% | +0.011(2 to 8) | 3 of 19 | −0.002(3 to 11) | 13 of 19 | 2.5(1 to 6) |
| 19.1% | +0.002(1 to 6) | 3 of 19 | −0.003(2 to 9) | 14 of 19 | 1.7(1 to 5) |
| 21.4% | +0.001(2 to 7) | 8 of 19 | −0.003(3 to 11) | 13 of 19 | 1.4(1 to 6) |

Up to seven sites, the mean is clearly positive in the cloud with a doping of 11.8%, which is the most similar one to the series. Beyond this distance it is small and not clearly different from zero, and for higher dopings most of the values are negative there. The authors of the experiment mention such negative values for large dopings. They name the trap and a remaining disorder of the lattice as possible reasons.

**A limit from the series.** The last column of the table is the mean square of the alternating magnetization of the disk, divided by its number of sites. We calculate it from the published correlations at all distances. For any region of an infinite lattice this quantity is an average of the structure factor over the wave vectors with positive weights. It cannot exceed the largest value of the structure factor for the same repulsion, temperature and doping. Currie et al. published the structure factor at two wave vectors, $(\pi,\pi)$ and $(2.79,\pi)$, and they expect its maximum near the second one at low temperature. At $T=0.1t$ the second value is the larger one, 2.57(36), and we take it as the limit. The cloud with a doping of 11.8% lies above it by 1.6 to 4.0 times the combined error. The cloud with a doping of 14.3% is compatible with it.

This comparison has several conditions. The cloud must be like a part of a homogeneous lattice with the repulsion and the temperature of the series, and the structure factor must not be larger at a wave vector that was not published. The doping of the series is uncertain as well. With an error of 1.4 percentage points, as for its point at $T=0.15t$, the limit changes by 17%, and the difference is 1.5 to 2.7 times the error. A doping of the cloud that varies between the images as much as the test above allows would raise its value by 12%. On the other hand, the cloud has more holes than the series, and at a doping of 10% its value would be about 5. The cloud thus seems to be ordered over longer distances than the series allows, but the evidence is weaker than that for the excess at the distance √2.

T. Wang ([arXiv:2612.39653](https://arxiv.org/abs/2612.39653)) gives the same quantity for a whole lattice of 8 × 8 sites with an edge, from tensor networks with a doping of 12.5%. In our normalization it is 2.41(4) at $T=t/16$ and 1.88(7) in the ground state. The first value is lower than that of the cloud with a doping of 11.8% and close to that of the cloud with 14.3%. Our own optimized states with full stripes give 1.87(5) with $D=16$ and 1.97(5) with $D=20$ for all 64 sites, in agreement with this ground state. The state before the optimization gives 1.91(5), so this agreement does not test the optimization. These three numbers come from the output of the calculation, which is not part of this folder.

## Tensor network

All results of the tensor network are preliminary. The brackets contain only the sampling error, and for the excess also the errors of the doping and of the approximate simulation.

**Without holes.** Correlation minus the published exact value, for 12 × 12 sites with an edge at zero temperature. The publication does not say over which sites the exact correlations are averaged. We therefore give the average over the inner 6 × 6 sites and over all sites. Pairs of nearest neighbours at the edge are correlated more strongly, so this distance depends on the choice. The evolution with $D=12$ had not converged as well as the one with $D=16$.

| Average | $D$ | Distance 1 | √2 | 2 | √5 | √8 | 3 |
|---|---:|---:|---:|---:|---:|---:|---:|
| inner sites | 12 | −0.019(5) | −0.012(4) | −0.013(4) | −0.015(4) | −0.007(4) |  |
| inner sites | 16 | +0.003(4) | +0.001(4) | +0.000(3) | −0.004(4) | +0.002(4) |  |
| all sites | 12 | −0.016(4) | −0.026(4) | −0.025(3) | −0.029(3) | −0.024(3) | −0.023(5) |
| all sites | 16 | +0.019(3) | +0.002(3) | +0.001(2) | −0.003(3) | −0.001(3) | −0.002(5) |

**With holes.** Excess over the approximate ground state for every state that was calculated. The energy per site belongs to the whole lattice, in units of $t$. "Evolution only" stands for states after the evolution in imaginary time, and "optimized" for states whose energy was lowered further. Where the energy is missing, it was not calculated.

| Start | Sites | Atoms | State | $D$ | Doping | Energy | Distance 1 | √2 | 2 | √5 |
|---|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| full stripes | 16 × 16 | 240 | evolution only | 12 | 9.7% |  | +0.001(2) | +0.020(2) | +0.018(3) | +0.016(3) |
| full stripes | 16 × 16 | 240 | evolution only | 16 | 9.9% | −0.6135(3) | +0.007(2) | +0.028(3) | +0.016(3) | +0.016(2) |
| full stripes | 16 × 16 | 224 | evolution only | 12 | 14.2% |  | +0.001(3) | +0.024(3) | +0.027(3) | +0.026(2) |
| full stripes | 16 × 16 | 224 | evolution only | 16 | 14.2% | −0.7242(3) | +0.001(3) | +0.023(3) | +0.025(3) | +0.025(2) |
| full stripes | 16 × 16 | 208 | evolution only | 12 | 19.0% |  | +0.001(2) | +0.029(2) | +0.028(2) | +0.027(2) |
| full stripes | 16 × 16 | 208 | evolution only | 16 | 19.3% | −0.8240(7) | +0.002(2) | +0.028(3) | +0.026(2) | +0.024(2) |
| full stripes | 8 × 8 | 56 | evolution only | 16 | 15.2% | −0.6948(3) | +0.002(2) | +0.012(2) | +0.018(2) | +0.009(2) |
| full stripes | 8 × 8 | 56 | evolution only | 20 | 15.1% | −0.6953(2) | −0.002(2) | +0.009(2) | +0.013(2) | +0.007(2) |
| full stripes | 8 × 8 | 56 | optimized | 16 | 15.7% | −0.6983(2) | +0.005(2) | +0.007(2) | +0.012(2) | +0.004(2) |
| full stripes | 8 × 8 | 56 | optimized | 20 | 15.6% | −0.6984(3) | +0.002(2) | +0.004(2) | +0.011(2) | +0.004(2) |
| half-filled stripes | 16 × 16 | 224 | evolution only | 12 | 12.8% | −0.7061(8) | −0.001(3) | +0.026(3) | −0.000(4) | +0.005(2) |
| half-filled stripes | 16 × 16 | 224 | evolution only | 16 | 12.9% | −0.7116(3) | −0.007(3) | +0.022(3) | +0.004(4) | +0.008(2) |
| half-filled stripes | 8 × 8 | 56 | evolution only | 12 | 14.4% | −0.6767(6) | −0.006(3) | +0.015(3) | +0.002(3) | +0.000(2) |
| half-filled stripes | 8 × 8 | 56 | evolution only | 16 | 14.3% | −0.6803(5) | −0.009(3) | +0.012(4) | +0.006(3) | −0.000(5) |
| random holes | 16 × 16 | 224 | evolution only | 16 | 14.0% | −0.7076(5) | −0.019(2) | +0.011(3) | +0.007(3) | +0.009(2) |
| random holes | 8 × 8 | 56 | evolution only | 12 | 13.3% | −0.6761(7) | −0.003(3) | +0.023(3) | +0.017(4) | +0.021(2) |
| random holes | 8 × 8 | 56 | evolution only | 16 | 13.8% | −0.6798(6) | −0.007(2) | +0.018(3) | +0.014(3) | +0.017(2) |
| random holes | 8 × 8 | 56 | optimized | 16 | 13.6% | −0.6876(2) | +0.007(2) | +0.023(3) | +0.010(3) | +0.012(2) |

**Region of the average.** Excess of three states with full stripes on 8 × 8 sites, averaged over three regions. The report uses the inner 6 × 6 sites. The holes collect in the middle, so the doping of a region grows when the region becomes smaller, and each excess is taken at the doping of its region. On the inner 6 × 6 sites the optimization lowers the excess at all three distances beyond nearest neighbours, and on the inner 4 × 4 sites at √2 and 2, while √5 is close to zero before and after. Over all sites it lowers the excess at the distances 2 and √5, but not at √2. The averages over all sites come from a separate sampling. They are higher because of the pairs that touch the edge. At the distance √2 these are 48 of the 98 pairs, and their correlation is +0.097(4), +0.113(4) and +0.106(5) in the order of the states. Their doping is higher than that of the edge sites alone, which is 8% to 9%. But even at this low doping the approximate simulation gives only +0.075 to +0.082. Without holes we see such an effect of the edge only between nearest neighbours.

| Region | State | $D$ | Doping | Distance 1 | √2 | 2 | √5 |
|---|---|---:|---:|---:|---:|---:|---:|
| all 64 sites | evolution only | 16 | 12.5% | +0.024(3) | +0.020(4) | +0.022(4) | +0.022(2) |
| all 64 sites | optimized | 16 | 12.5% | +0.034(3) | +0.024(4) | +0.014(4) | +0.016(2) |
| all 64 sites | optimized | 20 | 12.5% | +0.029(3) | +0.020(4) | +0.011(4) | +0.017(2) |
| inner 6 × 6 | evolution only | 16 | 15.2% | +0.002(2) | +0.012(2) | +0.018(2) | +0.009(2) |
| inner 6 × 6 | optimized | 16 | 15.7% | +0.005(2) | +0.007(2) | +0.012(2) | +0.004(2) |
| inner 6 × 6 | optimized | 20 | 15.6% | +0.002(2) | +0.004(2) | +0.011(2) | +0.004(2) |
| inner 4 × 4 | evolution only | 16 | 17.0% | −0.002(2) | +0.008(2) | +0.011(2) | +0.000(2) |
| inner 4 × 4 | optimized | 16 | 18.2% | −0.006(2) | +0.001(2) | +0.004(2) | −0.001(2) |
| inner 4 × 4 | optimized | 20 | 18.1% | −0.009(2) | −0.005(3) | +0.005(2) | −0.002(2) |

On 16 × 16 sites the region has a smaller effect on the mean. If only the inner 8 × 8 or 6 × 6 sites are averaged, the mean excess of full stripes with $D=16$ over the three dopings changes by less than 0.002 at every distance. For a single doping it changes by up to 0.02. These values were calculated from the samples, which are not part of this folder.

**Pairs across a stripe.** Correlations of the pairs on the same side and on opposite sides of a stripe, for 224 atoms on 16 × 16 sites and $D=16$. On the same side the two starts give similar values at the distances 2 and √5. The averages differ because half-filled stripes separate more pairs, and because these pairs have a lower correlation. The excess also depends on the doping of the inner region, which is 12.9% for half-filled stripes and 14.2% for full ones. The approximate simulation gives stronger correlations at the lower doping. This makes up 47% of the difference between the two excesses at the distance 2 and 37% at √5.

| Start | Distance | Separated pairs | Same side | Opposite sides |
|---|---:|---:|---:|---:|
| full stripes | √2 | 22% | +0.071(2) | +0.020(3) |
| full stripes | 2 | 12% | +0.057(2) | +0.032(4) |
| full stripes | √5 | 24% | +0.066(2) | +0.011(2) |
| half-filled stripes | √2 | 22% | +0.078(2) | +0.032(3) |
| half-filled stripes | 2 | 25% | +0.062(2) | −0.014(3) |
| half-filled stripes | √5 | 36% | +0.064(2) | +0.002(3) |

**Against the series expansion.** At the distance √2 and for full stripes, the correlation minus the series at $T=0.1t$ is −0.028(19), +0.001(10) and +0.001(8) for 16 × 16 sites and $D=16$, in the order of the dopings. For 8 × 8 sites it is −0.012(10) and −0.015(10) after the evolution and −0.018(10) and −0.021(10) after the optimization, for $D=16$ and 20. The error is almost entirely that of the series.

**Position of the stripes.** The region of 10 × 10 sites does not contain every position relative to the stripes equally often. If every position gets the same weight, the excess of the states with regular stripes and 224 atoms changes by less than 0.002 at every distance and for both $D$.

**Mean spins.** The correlation of the tensor network contains the product of the mean spins of the two sites (Methods of the report). For the states with $D=16$ on 16 × 16 sites this product makes up 52% to 74% of the correlation at the distances √2, 2 and √5 for full stripes, 42% to 53% for half-filled stripes and 46% to 50% for random holes. With $D=12$ it reaches 90%. For the optimized state with $D=20$ on 8 × 8 sites it is 33% to 48%, and without holes 73% to 84%. If the product were subtracted, full stripes with 224 atoms would lie below the approximate simulation, by 0.035, 0.013, 0.009 and 0.007 at the four distances.

**Contraction.** The network is contracted with a boundary of limited size $\chi$. For the optimized states on 8 × 8 sites, the energy per site changes by $2\times10^{-5}t$ if $\chi$ grows from 48 to 80 ($D=16$) and by $4\times10^{-5}t$ from 60 to 100 ($D=20$). These numbers come from the output of the calculation, which is not part of this folder. We made no such test for the correlations or for 16 × 16 sites.

**Energy.** For 8 × 8 sites with an edge and 56 atoms, W.-Y. Liu et al. ([arXiv:2502.13454](https://arxiv.org/abs/2502.13454)) give an energy per site of −0.69928(3) for their best tensor network and of −0.70449(129) for the extrapolation of a calculation with matrix product states (DMRG), in units of $t$. The gray vertical band of Fig. 3d is the second value. Our optimized states with full stripes reach −0.6983(2) with $D=16$ and −0.6984(3) with $D=20$. For 16 × 16 sites with an edge and 224 atoms, T. Wang ([arXiv:2612.39653](https://arxiv.org/abs/2612.39653)) gives −0.72917(25) for a tensor network of the same kind with $D=40$. It was found by an evolution in imaginary time as well, without a further optimization. Our states on this lattice have $D=16$. They reach −0.7242(3) with full stripes, −0.7116(3) with half-filled stripes and −0.7076(5) from random holes, so all of them lie clearly above that value. For full stripes the difference is 0.0049(4). Two effects can contribute to it. One is the size of the bonds. With $D=16$ the energy of T. Wang is −0.7252(1), which we read from the coordinates of Fig. 1(b), and ours is only 0.0010(3) higher. The other effect is the position of the stripes. In the state of T. Wang with $D=32$ they are centred on a column of sites, and in ours they lie between the columns 4 and 5 and between 12 and 13. T. Wang finds that the first position is lower by 0.0040(3) per site for $D=32$. The article does not say where the stripes lie for $D=16$, so these numbers do not separate the two effects. For half-filled stripes we left out one of three runs for the energy, −0.7148(19), because its variance per site was 0.97 and that of the others 0.04.
