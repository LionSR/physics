# Checks with their numbers

All numbers come from `code/figure-reproduction/checks.py`, unless the text names another source. Distances are pairs of numbers, first along the chains and then across them: (0,1) stands for neighbouring chains, (1,1) for the diagonal, and (1,0) for two neighbours in the same chain. "Exchange only" and "Exchange and hopping" are the two models of the tensor network. Brackets contain the standard error of the last digits. Differences are the calculation minus the experiment, unless stated otherwise. A mean difference is taken over the six dopings from 15.6% to 24.8%, as in Table 2 of the [report](../paper/report.md).

## Places of the empty sites

Every doubly occupied site leaves another site empty. The report considers three cases: these empty sites are at random places, they behave like the holes, or half of the virtual hops across the chains are visible and the other empty sites are at random places. The tables also contain the case that all virtual hops are visible. The mean density excludes it, as shown below.

**Tensor network.** Mean differences to the experiment, and the calculated correlation of two neighbours in a chain at a doping of 18%, where the experiment found −0.255(11). The first three cases for $T=0.40t_x$ are Table 2 of the report.

| Places | Model | $T/t_x$ | (0,1) | (1,1) | (0,2) | (0,3) | (1,0) at 18% |
|---|---|---:|---:|---:|---:|---:|---:|
| At random | Exchange only | 0.40 | +0.013(6) | +0.015(4) | −0.014(6) | −0.023(7) | −0.307 |
| At random | Exchange only | 0.33 | +0.034(6) | +0.020(5) | −0.012(6) | −0.022(7) | −0.327 |
| At random | Exchange and hopping | 0.40 | −0.019(6) | +0.006(4) | −0.041(6) | −0.020(7) | −0.288 |
| At random | Exchange and hopping | 0.33 | −0.009(6) | +0.009(5) | −0.053(6) | −0.015(7) | −0.300 |
| Like the holes | Exchange only | 0.40 | +0.037(7) | +0.022(5) | −0.009(6) | −0.022(7) | −0.435 |
| Like the holes | Exchange only | 0.33 | +0.064(7) | +0.024(5) | −0.008(7) | −0.017(7) | −0.462 |
| Like the holes | Exchange and hopping | 0.40 | −0.002(6) | +0.010(5) | −0.047(6) | −0.016(7) | −0.405 |
| Like the holes | Exchange and hopping | 0.33 | +0.009(7) | +0.015(5) | −0.059(7) | −0.011(7) | −0.422 |
| Half of the virtual hops visible | Exchange only | 0.40 | −0.013(6) | +0.013(4) | −0.017(6) | −0.023(7) | −0.347 |
| Half of the virtual hops visible | Exchange only | 0.33 | +0.006(6) | +0.017(5) | −0.015(6) | −0.023(7) | −0.367 |
| Half of the virtual hops visible | Exchange and hopping | 0.40 | −0.049(6) | +0.003(4) | −0.029(6) | −0.020(7) | −0.327 |
| Half of the virtual hops visible | Exchange and hopping | 0.33 | −0.041(6) | +0.006(5) | −0.038(6) | −0.015(7) | −0.338 |
| All virtual hops visible | Exchange only | 0.40 | −0.040(6) | +0.010(4) | −0.021(6) | −0.024(7) | −0.386 |
| All virtual hops visible | Exchange only | 0.33 | −0.022(6) | +0.014(5) | −0.019(6) | −0.023(7) | −0.406 |
| All virtual hops visible | Exchange and hopping | 0.40 | −0.078(6) | +0.000(4) | −0.017(6) | −0.020(7) | −0.365 |
| All virtual hops visible | Exchange and hopping | 0.33 | −0.072(6) | +0.003(5) | −0.023(6) | −0.015(7) | −0.376 |

**Published simulation.** One hole in every chain, evaluated like the experiment, next to the measured values at the same doping of the images. If the empty sites of doubly occupied sites behave like the holes, fewer empty sites are at random places, and one hole per chain then corresponds to a lower doping.

| Places | Doping | (0,1) | Measured | (1,1) | Measured | (0,2) | Measured |
|---|---:|---:|---:|---:|---:|---:|---:|
| At random | 18.0% | +0.084 | +0.069(10) | +0.026 | +0.023(6) | +0.001 | +0.027(10) |
| Like the holes | 15.3% | +0.120 | +0.096(14) | +0.037 | +0.033(10) | +0.002 | −0.010(14) |
| Half of the virtual hops visible | 18.0% | +0.052 | +0.069(10) | +0.024 | +0.023(6) | −0.003 | +0.027(10) |
| All virtual hops visible | 18.0% | +0.021 | +0.069(10) | +0.021 | +0.023(6) | −0.007 | +0.027(10) |

**Images of virtual hops.** The table gives the change of the correlations on small lattices if all virtual hops across the chains are visible, instead of doubly occupied sites whose empty sites are at random places. The doping of the images is 18% and the temperature $0.40t_x$. "Doubly occupied" is the share of sites with two atoms that the virtual hops cause. The report uses half of the mean of the values on 4 × 3 sites with the two positions of the higher chains and the value on 3 × 4 sites (`code/src/virtual_pairs.py`). Two chains apart, a lattice with three chains has only one of the two kinds of pairs.

| Model | $T/t_x$ | Lattice | Potential | Doubly occupied | (0,1) | (1,1) | (0,2) | (0,3) | (1,0) | (2,0) | (3,0) |
|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Exchange only | 0.40 | 4 × 3 | higher outer chains | 1.2% | −0.060 | −0.003 | −0.018 |  | −0.081 | −0.036 | −0.011 |
| Exchange and hopping | 0.40 | 4 × 3 | higher outer chains | 1.3% | −0.076 | −0.005 | +0.051 |  | −0.077 | −0.031 | −0.008 |
| Exchange only | 0.40 | 4 × 3 | lower outer chains | 1.2% | −0.063 | −0.006 | +0.002 |  | −0.077 | −0.034 | −0.011 |
| Exchange and hopping | 0.40 | 4 × 3 | lower outer chains | 1.2% | −0.061 | −0.006 | −0.000 |  | −0.079 | −0.035 | −0.011 |
| Exchange only | 0.40 | 3 × 4 | one higher and one lower outer chain | 1.4% | −0.064 | −0.004 | −0.008 | −0.001 | −0.079 | −0.046 |  |
| Exchange and hopping | 0.40 | 3 × 4 | one higher and one lower outer chain | 1.4% | −0.071 | −0.005 | +0.029 | −0.000 | −0.075 | −0.040 |  |

**Test of these images.** Thermal states on 3 × 3 sites at $T=0.40t_x$ with a hole density of 14%, without lost atoms. In the complete Hubbard model the virtual hops can be made visible or hidden. "Hidden" means that the lattice is frozen so slowly that they end.

| | (0,1) | (0,2) | (1,1) | (1,0) | (2,0) |
|---|---:|---:|---:|---:|---:|
| Complete model, virtual pairs hidden | +0.180 | −0.099 | +0.080 | −0.858 | −0.572 |
| Complete model, virtual pairs visible | +0.043 | −0.020 | +0.030 | −0.720 | −0.414 |
| Terms used here, virtual pairs visible | +0.042 | −0.026 | +0.044 | −0.730 | −0.473 |

**Share of doubly occupied sites.** The lattices above have two thirds (4 × 3 sites) or three quarters (3 × 4 sites) of a bond across the chains per site, and a large lattice has one. The table gives the share of doubly occupied sites for one bond per site, as the range over the lattices and both models, for four dopings of the images. The published share is 2.3(4)%.

| $T/t_x$ | 15% | 18% | 21% | 25% |
|---:|---:|---:|---:|---:|
| 0.40 | 1.9% to 2.0% | 1.7% to 1.9% | 1.6% to 1.8% | 1.4% to 1.6% |
| 0.33 | 2.1% to 2.2% | 1.9% to 2.1% | 1.7% to 1.9% | 1.5% to 1.7% |

**What the freezing leaves.** In the simulation of the preparation on 3 × 3 sites, 1.2% of the sites hold two atoms at the end of the ramp. After the freezing it is 0.3% for a linear ramp of the depths and 0.1% for an exponential one, which is 22% and 5% of the first value. For one bond across the chains per site, the larger of the two means 0.4%.

**Density of the two kinds of chains.** For the potential of the experiment, 96% of the virtual hops across the chains move an atom from a higher to a lower chain. If all of them were visible, a lower chain would hold 0.061 to 0.072 more atoms per site than a higher one for the shares of the table at a doping of 18%, and 0.080(14) more for the published share. This includes the lost atoms.

The published mean density of the 109 sites (`data/published_density.csv`) differs between neighbouring chains by 0.030(4). This value is the alternating part next to a smooth profile of second order, and its error comes from leaving out one chain at a time. Between neighbouring sites along the chains, where no difference is expected, the same calculation gives 0.002(3). The mean of the map is 0.829 atoms per site. In the images 81% of the sites are occupied and 2.3(4)% hold two atoms, so the map counts both atoms of a doubly occupied site. The article gives an imbalance of about 0.037. The map gives nearly the same value, 0.036, if the difference is divided by its mean.

If the same chains are the higher ones in all images and nothing else moves atoms into the higher chains, at most 38% of the virtual hops are visible for the published share, and at most 42% to 49% for the calculated shares. The offset scan (Fig. S4b of the preprint) gives an imbalance of 0.036(28) and is too inaccurate to decide.

**Two atoms that move together.** Two atoms of two higher chains can move onto the empty site between them. This leaves two empty sites exactly two chains apart. One such event in 21 images at $T=0.40t_x$, or in 24 images at $T=0.33t_x$, would be the whole mean difference between the experiment and the calculation with the exchange only at this distance. A round cloud of 109 sites has 87 pairs of sites two chains apart. In 21 images there are about 50 doubly occupied sites.

## Images

**From the holes to the images.** The table shows how the correlations change if the properties of the images are added one after another, for the model with the hopping at $T=0.40t_x$ and a doping of 18%. In the second and the third row the same share of the atoms is missing in every image. The last calculated row takes into account that the images are sorted by their number of empty sites. The measured diagonal value belongs to a doping of 17.4%.

| | (1,0) | (2,0) | (0,1) | (1,1) | (0,2) |
|---|---:|---:|---:|---:|---:|
| No atom missing | −0.627(3) | −0.189(5) | +0.095(5) | +0.035(4) | −0.044(6) |
| 4.2% of the atoms lost | −0.381(3) | −0.128(4) | +0.058(4) | +0.028(3) | −0.027(4) |
| Also 2.3% doubly occupied sites | −0.258(2) | −0.089(3) | +0.042(4) | +0.025(3) | −0.020(4) |
| Also sorted by the number of empty sites | −0.288(2) | −0.098(3) | +0.046(3) | +0.025(2) | −0.022(3) |
| Measured | −0.255(11) | −0.102(14) | +0.071(13) | +0.025(8) | +0.019(13) |

**What the groups of images contain.** The table gives the mean density of the holes for every doping of Fig. 3 of the [report](../paper/report.md), the share of the empty sites that are not holes, and the factor that is left of a correlation. The last two columns would hold if the same share of the atoms were missing in all images.

| Doping | Holes | Not holes | Factor | Not holes, same share | Factor, same share |
|---:|---:|---:|---:|---:|---:|
| 11.9% | 8.2% | 31% | 0.44 | 53% | 0.20 |
| 13.8% | 9.6% | 30% | 0.44 | 45% | 0.26 |
| 15.6% | 10.9% | 30% | 0.44 | 39% | 0.32 |
| 17.4% | 12.1% | 30% | 0.43 | 35% | 0.37 |
| 19.3% | 13.3% | 31% | 0.42 | 31% | 0.42 |
| 21.1% | 14.5% | 31% | 0.40 | 28% | 0.45 |
| 22.9% | 15.6% | 32% | 0.39 | 25% | 0.48 |
| 24.8% | 16.7% | 33% | 0.37 | 23% | 0.51 |

**Change with the doping.** The table gives the slope of a straight line through the values at the six dopings from 15.6% to 24.8%, for a change of the doping by 10 percentage points. In the calculation nearly the whole decrease between neighbouring chains comes from the sorting of the images. Without it, the attraction would hardly depend on the doping.

| Model | $T/t_x$ | (0,1), not sorted | (0,1) | Difference | (1,1), not sorted | (1,1) | Difference |
|---|---:|---:|---:|---:|---:|---:|---:|
| Measured |  |  | −0.062(20) |  |  | −0.032(14) |  |
| Exchange only | 0.40 | −0.003 | −0.038 | +0.024(21) | −0.008 | −0.019 | +0.013(15) |
| Exchange only | 0.33 | −0.000 | −0.048 | +0.015(20) | −0.023 | −0.031 | +0.001(15) |
| Exchange and hopping | 0.40 | +0.006 | −0.017 | +0.046(20) | −0.014 | −0.018 | +0.014(15) |
| Exchange and hopping | 0.33 | +0.007 | −0.022 | +0.040(20) | −0.009 | −0.016 | +0.016(15) |

**Groups of images and the offset.** The formula of the authors for the offset, with three neighbouring numbers of empty sites in every group and the published numbers of images, gives the eight published offsets to 0.00005. If the number of holes in the formula were larger than the published doping by the 2.3% of the doubly occupied sites, the offsets would differ by +0.021. The doping thus counts the empty sites as they appear in the images. If we use only those samples of the tensor network whose number of empty sites lies in such a group, the correlations change on average by at most 0.002.

**Average over the pairs.** The authors calculate the ratio for every pair of sites and take the mean over all pairs at a distance. We divide the sum of the products by the sum of the products of the densities. For the images of the tensor network with missing atoms both agree to 0.001 on average over the states.

**Numbers of images.** The bars of Fig. S5a add up to 10,416 images, and the article counts 10,421. The number of empty sites has the mean 20.7 and the variance 16.4. In our description, 6.5 of them are not holes on average, with a variance of 6.3. With a normal distribution of the number of holes, the share of images with a given number of empty sites agrees with the published one to 0.004.

**The factor.** We test the factor $[(1-a)h/n]^2$ with images of the tensor network from which atoms were removed at random, with the same share in every image. The correlations agree to 0.001 across the chains and to 0.009 along them. The larger difference occurs at the lowest density. There, the few doubly occupied sites of the tensor network matter.

**Doubly occupied sites.** The published share is 2.3(4)%. The table gives the calculated correlations at $T=0.40t_x$ and a doping of 18% for the limits of this error, and without doubly occupied sites.

| Share | Model | $T/t_x$ | (0,1) | (1,1) | (0,2) | (0,3) | (1,0) | (2,0) | (3,0) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.9% | Exchange only | 0.40 | +0.088 | +0.036 | +0.007 | +0.007 | −0.328 | −0.117 | −0.011 |
| 1.9% | Exchange and hopping | 0.40 | +0.049 | +0.026 | −0.023 | +0.012 | −0.307 | −0.104 | −0.015 |
| 2.3% | Exchange only | 0.40 | +0.084 | +0.035 | +0.006 | +0.006 | −0.307 | −0.110 | −0.011 |
| 2.3% | Exchange and hopping | 0.40 | +0.046 | +0.025 | −0.022 | +0.011 | −0.288 | −0.098 | −0.015 |
| 2.7% | Exchange only | 0.40 | +0.080 | +0.033 | +0.005 | +0.006 | −0.287 | −0.104 | −0.011 |
| 2.7% | Exchange and hopping | 0.40 | +0.044 | +0.024 | −0.022 | +0.010 | −0.270 | −0.093 | −0.014 |
| none | Exchange only | 0.40 | +0.109 | +0.043 | +0.012 | +0.009 | −0.435 | −0.150 | −0.013 |
| none | Exchange and hopping | 0.40 | +0.062 | +0.028 | −0.029 | +0.014 | −0.405 | −0.134 | −0.015 |

**Share of missing atoms from the repulsion along the chains.** The calculated repulsion of neighbours in a chain is somewhat stronger than the measured one. In this test we choose the share of doubly occupied sites so that both agree at a doping of 18%. The table gives this share, the share of the empty sites that are not holes, and the mean differences to the experiment as in Table S1 of the [details](details.md). The differences two and three chains apart change by at most 0.003.

| Model | $T/t_x$ | Doubly occupied | Not holes | (0,1) | (1,1) | (0,2) | (0,3) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Exchange only | 0.40 | 3.4% | 37% | +0.003(6) | +0.011(4) | −0.016(6) | −0.024(7) |
| Exchange only | 0.33 | 3.7% | 38% | +0.017(6) | +0.016(4) | −0.013(6) | −0.025(7) |
| Exchange and hopping | 0.40 | 3.1% | 35% | −0.024(6) | +0.005(4) | −0.039(6) | −0.021(7) |
| Exchange and hopping | 0.33 | 3.3% | 36% | −0.017(6) | +0.007(4) | −0.050(6) | −0.016(7) |

## Holes far apart

**Different distances.** The published values for a doping of 18% at the same position along the chains, and the calculation. The numbers are the distance in chains.

| | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| Measured | +0.071(13) | +0.019(13) | +0.037(14) | +0.041(16) | +0.016(17) | −0.011(19) |
| Exchange only, $T=0.40t_x$ | +0.084(3) | +0.006(3) | +0.006(5) | +0.007(4) | +0.011(4) | +0.003(5) |

**Displaced holes.** Mean correlation over all distances from two to six chains at a doping of 18% (Fig. 2c of the report). The measured values come from the published map. It has no errors. For the same position along the chains the error follows from the published errors of Fig. 2b, and for displaced holes from the scatter of the values. For the calculations the error is the largest sampling error of a single displacement.

| | $T/t_x$ | Same position | Displaced by 1 or 2 sites | Displaced by 3 to 6 sites |
|---|---:|---:|---:|---:|
| Measured |  | +0.020(7) | +0.013(6) | +0.002(4) |
| Exchange only | 0.40 | +0.007(2) | +0.006(1) | +0.005(2) |
| Exchange only | 0.33 | +0.007(2) | +0.006(2) | +0.006(2) |
| Exchange and hopping | 0.40 | +0.002(2) | +0.006(1) | +0.006(2) |
| Exchange and hopping | 0.33 | −0.002(2) | +0.005(2) | +0.006(2) |

**Lower dopings.** The mean differences if all dopings are included for which the states of the tensor network give a value. The model with the hopping does not reach the two lowest dopings.

| Model | $T/t_x$ | Lowest doping | (0,1) | (1,1) | (0,2) | (0,3) |
|---|---:|---:|---:|---:|---:|---:|
| Exchange only | 0.40 | 13.8% | +0.013(6) | +0.014(4) | −0.013(6) | −0.019(7) |
| Exchange only | 0.33 | 11.9% | +0.035(6) | +0.020(4) | −0.009(6) | −0.018(7) |
| Exchange and hopping | 0.40 | 15.6% | −0.019(6) | +0.006(4) | −0.041(6) | −0.020(7) |
| Exchange and hopping | 0.33 | 15.6% | −0.009(6) | +0.009(5) | −0.053(6) | −0.015(7) |

## Published simulation

**Density for one hole per chain.** For one hole in every chain the density appears only in Fig. S10, for a lattice with 8 × 4 sites, as an area above every site. We read the heights, take the lower edge of the areas as zero, and normalize the sum to one hole. The table gives the density for the four sites from the end to the middle of a chain and the correlations in the image.

| Density | Site 1 | Site 2 | Site 3 | Site 4 | (0,1) | (1,1) | (0,2) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Free holes | 0.058 | 0.130 | 0.154 | 0.158 | +0.084 | +0.026 | +0.001 |
| Read from Fig. S10 | 0.054 | 0.125 | 0.156 | 0.164 | +0.077 | +0.018 | −0.005 |

**Free holes.** The simulation has the same number of holes in every chain. If the holes of two chains do not influence each other, the published quantity is the mean product of their densities, divided by the square of the mean density, minus one. For free holes on a chain of eight sites this can be calculated without any adjusted parameter. The densities agree with the published ones for two holes per chain to 0.003. The published correlations of holes two chains apart agree with free holes to 0.003 at all distances along the chains for $T=0.41t_x$, and to 0.005 for all temperatures above $0.4t_x$. With one hole per chain and at lower temperatures, the published value for the distance (0,2) is larger than that of free holes, by 0.011, 0.022 and 0.045 at $T/t_x=0.35$, 0.30 and 0.25. The simulated holes two chains apart thus begin to attract each other when it becomes colder.

**Other temperatures.** The published values for one hole per chain (Fig. S11c), evaluated like the experiment. They were read from the figure, and at $T=0.41t_x$ they differ from the source data in Table 1 of the report by 0.001.

| $T/t_x$ | (0,1) | (0,2) |
|---:|---:|---:|
| 0.25 | +0.157 | +0.018 |
| 0.30 | +0.125 | +0.009 |
| 0.35 | +0.103 | +0.004 |
| 0.41 | +0.085 | +0.002 |
| 0.50 | +0.068 | −0.000 |

## Tensor network

**Exact solution on 4 × 4 sites.** Network minus exact solution, without missing atoms and with all sites. The exact solution has the terms of second order along the chains in place of the doubly occupied sites. The numbers are means over two temperatures and two chemical potentials. Across the chains single states differ from the exact solution by up to 0.030, with errors of up to 0.025. The states with the higher chemical potential have 11% to 14% holes. With $D=24$ their correlations across the chains change by 0.018 (root mean square), less than the errors of 0.024.

| Model | $D$ | (0,1) | (1,1) | (0,2) | (0,3) | (1,0) | (2,0) | (3,0) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Exchange only | 16 | −0.012(7) | +0.002(5) | +0.003(8) | −0.003(9) | +0.009(3) | +0.016(7) | +0.034(19) |
| Exchange only | 24 | −0.008(8) | +0.001(6) | −0.010(7) | +0.002(9) | +0.008(3) | +0.018(7) | +0.025(15) |
| Exchange and hopping | 16 | −0.013(7) | −0.011(4) | +0.015(6) | −0.014(9) | +0.014(3) | +0.006(6) | +0.018(16) |
| Exchange and hopping | 24 | −0.008(7) | −0.004(5) | +0.005(6) | −0.004(9) | +0.006(3) | +0.009(6) | +0.002(15) |

**Energy on 4 × 4 sites.** Energy per site in units of $t_x$, exact and in the network with two bond dimensions. The part along the chains contains the hopping and the doubly occupied sites. The part across the chains is the exchange. For the model with the hopping over two chains it was not calculated.

| Model | $T/t_x$ | Holes | Along, exact | $D=16$ | $D=24$ | Across, exact | $D=16$ | $D=24$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Exchange only | 0.40 | 19% | −0.293 | −0.290(3) | −0.291(3) | −0.153 | −0.154(1) | −0.153(1) |
| Exchange only | 0.40 | 12% | −0.205 | −0.204(3) | −0.204(3) | −0.185 | −0.185(1) | −0.184(1) |
| Exchange only | 0.33 | 19% | −0.304 | −0.299(3) | −0.302(3) | −0.164 | −0.167(1) | −0.166(1) |
| Exchange only | 0.33 | 12% | −0.200 | −0.196(3) | −0.196(3) | −0.204 | −0.204(1) | −0.205(1) |
| Exchange and hopping | 0.40 | 20% | −0.298 | −0.295(2) | −0.295(3) |  |  |  |
| Exchange and hopping | 0.40 | 13% | −0.217 | −0.215(3) | −0.216(3) |  |  |  |
| Exchange and hopping | 0.33 | 20% | −0.309 | −0.304(3) | −0.305(3) |  |  |  |
| Exchange and hopping | 0.33 | 13% | −0.216 | −0.215(3) | −0.215(3) |  |  |  |

**More states on 12 × 12 sites.** Difference to the state of the report with the same model, temperature and chemical potential, without missing atoms. For the errors the same groups of Markov chains are left out in both states. The changes with $D=24$ have a root mean square of 0.016, and their sampling errors 0.008. Without the sampling errors 0.013 is left. In the images this shrinks to 0.005 on average over the six dopings of Table 2 of the report. For $D=24$ the contraction keeps 48 states. The states in this table have 22% to 23% holes, and the six dopings correspond to 11% to 17%.

The changes with 64 states in the contraction have a root mean square of 0.008. For the exchange only they agree with the sampling errors. In the model with the hopping 62% of the images are the same in both runs, which used the same random numbers, and the errors are smaller. The largest change there is −0.016(6).

| Change | Model | $T/t_x$ | (0,1) | (1,1) | (0,2) | (0,3) | (1,0) | (2,0) | (3,0) | (0,4) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $D=24$ | Exchange and hopping | 0.40 | +0.002(9) | −0.007(5) | −0.020(10) | −0.005(10) | −0.010(6) | +0.024(10) | −0.014(9) | −0.030(9) |
| $D=24$ | Exchange and hopping | 0.33 | +0.023(8) | −0.001(6) | +0.013(7) | −0.020(9) | −0.008(5) | +0.010(7) | −0.020(7) | +0.002(10) |
| 64 states in the contraction | Exchange only | 0.40 | +0.006(10) | −0.002(8) | −0.003(8) | +0.013(11) | +0.002(6) | −0.004(8) | +0.016(10) | +0.003(12) |
| 64 states in the contraction | Exchange and hopping | 0.40 | −0.009(4) | +0.005(4) | −0.008(5) | −0.002(5) | +0.002(3) | +0.005(4) | +0.001(6) | −0.016(6) |

**Numbers of atoms.** The numbers of atoms with spin up and down are not fixed in the network. On 144 sites both have the same mean within 0.4, between 54 and 67 in the different states, and a standard deviation of 3.5 to 4.3 (`data/evaluation.csv`). In the model with the hopping, a potential of $\mp0.045t_x$ gives the higher and the lower chains nearly the same density. The densities of their holes differ by at most 0.010, which is 12% at the lowest density at $T=0.33t_x$.

**Regions.** The report leaves out the outermost sites and uses the inner 100 sites. The table compares regions of 100, 64 and 36 sites at a doping of 18%. In a smaller region the offset is larger, and at long distances the result then depends on whether it is subtracted.

| Model | $T/t_x$ | Sites | Offset | (0,1) | (1,1) | (0,2) | (0,3) | (1,0) | (2,0) | (3,0) |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Exchange only | 0.40 | 100 | −0.006 | +0.084 | +0.035 | +0.006 | +0.006 | −0.307 | −0.110 | −0.011 |
| Exchange only | 0.40 | 100, not subtracted |  | +0.078 | +0.028 | −0.000 | +0.000 | −0.313 | −0.117 | −0.017 |
| Exchange only | 0.40 | 64 | −0.007 | +0.087 | +0.034 | +0.007 | +0.011 | −0.301 | −0.103 | −0.012 |
| Exchange only | 0.40 | 64, not subtracted |  | +0.079 | +0.027 | −0.001 | +0.003 | −0.309 | −0.110 | −0.020 |
| Exchange only | 0.40 | 36 | −0.013 | +0.097 | +0.038 | +0.013 | +0.018 | −0.293 | −0.092 | −0.002 |
| Exchange only | 0.40 | 36, not subtracted |  | +0.084 | +0.025 | −0.000 | +0.005 | −0.306 | −0.105 | −0.016 |
| Exchange and hopping | 0.33 | 100 | −0.008 | +0.058 | +0.028 | −0.038 | +0.016 | −0.300 | −0.111 | −0.016 |
| Exchange and hopping | 0.33 | 100, not subtracted |  | +0.050 | +0.020 | −0.046 | +0.008 | −0.308 | −0.119 | −0.023 |
| Exchange and hopping | 0.33 | 64 | −0.011 | +0.058 | +0.034 | −0.037 | +0.019 | −0.293 | −0.100 | −0.010 |
| Exchange and hopping | 0.33 | 64, not subtracted |  | +0.047 | +0.023 | −0.048 | +0.008 | −0.304 | −0.110 | −0.021 |
| Exchange and hopping | 0.33 | 36 | −0.018 | +0.064 | +0.037 | −0.031 | +0.033 | −0.284 | −0.088 | +0.002 |
| Exchange and hopping | 0.33 | 36, not subtracted |  | +0.046 | +0.019 | −0.049 | +0.015 | −0.302 | −0.106 | −0.016 |

**Temperature.** The model with the exchange only at a doping of 18%.

| $T/t_x$ | (0,1) | (1,1) | (0,2) | (0,3) | (1,0) | (2,0) | (3,0) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.40 | +0.084(3) | +0.035(2) | +0.006(3) | +0.006(5) | −0.307(2) | −0.110(3) | −0.011(3) |
| 0.33 | +0.109(3) | +0.042(3) | +0.009(3) | +0.007(4) | −0.327(2) | −0.145(3) | −0.026(4) |
| 0.29 | +0.121(4) | +0.049(2) | +0.009(4) | +0.007(4) | −0.334(2) | −0.168(4) | −0.035(3) |

**Range of densities.** Below the lowest calculated density of the holes we take the correlation as constant. At a doping of 15.6% this concerns 23% of the images in the model with the hopping at $T=0.40t_x$, and at most 11% in the others. If it concerns more than a quarter of the images, we give no value.

**Two kinds of chains.** The model with the hopping, as a mean over the six dopings from 15.6% to 24.8%: correlation two chains apart for two higher and for two lower chains, their difference, and the same difference if only the part of the repulsion exists that is left at the end of the ramp after the freezing, with the range of this part from Table S2 of the [details](details.md). For the published images we expect an error of 0.013 of this difference, if each kind has half of the pairs.

| $T/t_x$ | Higher chains | Lower chains | Difference | After ramp and freezing |
|---:|---:|---:|---:|---:|
| 0.40 | −0.046 | +0.005 | −0.050 | −0.022 (−0.015 to −0.032) |
| 0.33 | −0.061 | −0.001 | −0.060 | −0.022 (−0.013 to −0.035) |

## Hamiltonian

**Hopping over two chains.** The strength of the hopping from the exact solution of three sites across the chains, for the couplings of the experiment (`code/src/columns.py`). The last column includes the direct hopping of −7 Hz over two chains, which follows from the bands of the lattice and which the calculations leave out. The authors give the formula $t_y^2/\Delta$, which means 22 Hz. They also write that $J_y$ is about three times this hopping, which would mean about 35 Hz. In the states of the model with the hopping, 49% to 61% of the pairs of atoms that take part in this hopping between two higher chains form a singlet. The mean strength is then 57 to 65 Hz, 2.6 to 2.9 times the estimate.

| Chains | Site in between | Strength (Hz) | With the direct hopping (Hz) |
|---|---|---:|---:|
| Hopping along a chain |  | 163 |  |
| Estimate $t_y^2/\Delta$ | not considered | 22 |  |
| Two higher chains | empty | 22 | 29 |
| Two higher chains | atom in a triplet with the moving one | 22 | 29 |
| Two higher chains | atom in a singlet with the moving one | 93 | 86 |
| Two lower chains | empty | 22 | 15 |
| Two lower chains | atom in a triplet with the moving one | 22 | 15 |
| Two lower chains | atom in a singlet with the moving one | 5 | 11 |

**Doubly occupied sites.** The table compares the thermal state of the complete Hubbard model with three Hamiltonians without doubly occupied sites, on 3 × 3 sites at $T=0.40t_x$ with a hole density of 14%. The terms used here give the repulsion two chains apart to 0.006, while those of the second order make it too strong by 28%.

| | (0,1) | (0,2) | (1,1) | (1,0) | (2,0) |
|---|---:|---:|---:|---:|---:|
| Complete Hubbard model | +0.180 | −0.099 | +0.080 | −0.858 | −0.572 |
| Terms used here | +0.168 | −0.093 | +0.068 | −0.877 | −0.617 |
| Second order | +0.170 | −0.126 | +0.071 | −0.871 | −0.603 |
| Exchange only | +0.226 | +0.008 | +0.088 | −0.894 | −0.652 |

## Preparation

**Couplings during the ramp.** The published depths of the lattice give $t_x=163$ Hz, $t_y=252$ Hz and an exchange of 100 Hz at the end, in agreement with the published 163(10), 253(13) and 104(23) Hz. The exchange has 61% of its final strength 2 ms before the end of the ramp, 24% at 6 ms and 10% at 10 ms. Its integral over the time corresponds to 4.2 ms at full strength (`code/src/lattice.py`).

**Ramp on all lattices.** The first columns give the lattice, the temperature at the start in units of the $t_x$ of that time, and the temperature of the thermal state with the same energy at the end. Then follow the part of the attraction (0,1) at the end of the ramp, and the part of the repulsion between two higher chains at the end, 2 ms later, and as a mean from 5 to 20 ms, in percent of the thermal value. For the repulsion there are two numbers. The first one is corrected for the correlation between the numbers of holes in the two chains, and the second one is not. The last four columns give the ratio of the spin correlations of neighbours along and across the chains at the same times and in the thermal state. The mean density of the holes is 14%.

| Lattice | Start | End | Attraction | Repulsion, end | 2 ms later | From 5 ms on | Spins, end | 2 ms later | From 5 ms on | Thermal |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 × 3 | 0.15 | 0.41 | 103 | 84, 60 | 108, 86 | 86, 69 | 0.56 | 0.42 | 0.52 | 0.26 |
| 3 × 3 | 0.20 | 0.47 | 90 | 83, 51 | 115, 76 | 92, 61 | 0.60 | 0.44 | 0.51 | 0.25 |
| 4 × 3 | 0.15 | 0.35 | 105 | 60, 52 | 83, 78 | 87, 79 | 0.51 | 0.35 | 0.38 | 0.25 |
| 4 × 3 | 0.20 | 0.41 | 94 | 62, 47 | 92, 73 | 90, 74 | 0.54 | 0.36 | 0.37 | 0.24 |
| 5 × 3 | 0.15 | 0.31 | 106 | 36, 46 | 71, 75 | 83, 84 | 0.49 | 0.35 | 0.34 | 0.24 |
| 5 × 3 | 0.20 | 0.37 | 95 | 45, 45 | 84, 76 | 90, 84 | 0.52 | 0.35 | 0.33 | 0.23 |
| 4 × 4 | 0.15 | 0.38 | 106 | 49, 42 | 75, 72 | 79, 78 | 0.48 | 0.29 | 0.26 | 0.23 |
| 4 × 4 | 0.20 | 0.43 | 97 | 53, 42 | 83, 71 | 85, 78 | 0.51 | 0.31 | 0.27 | 0.22 |

**Changes of the ramp.** Correlations at the end of the ramp for a start temperature of $0.15$. "Direct hopping" adds the hopping of −7 Hz over two chains that the bands of the lattice contain, and "tilt" a difference of the potential between two chains at the distance two. The repulsion is given with and without the correction for the numbers of holes. Only a tilt of 200 Hz, twice the exchange, changes the two numbers strongly, and then they contradict each other.

| Change | Lattice | (0,1) | (0,2), corrected | (0,2) | Thermal, corrected | Thermal | Part (%) | Spins |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Published ramp | 3 × 3 | +0.075 | −0.042 | −0.103 | −0.050 | −0.172 | 84, 60 | 0.56 |
| Published ramp | 4 × 3 | +0.108 | −0.044 | −0.128 | −0.073 | −0.244 | 60, 52 | 0.51 |
| Four times slower | 3 × 3 | +0.089 | −0.037 | −0.097 | −0.057 | −0.155 | 65, 62 | 0.38 |
| Four times slower | 4 × 3 | +0.120 | −0.056 | −0.157 | −0.090 | −0.238 | 62, 66 | 0.31 |
| Direct hopping | 3 × 3 | +0.076 | −0.039 | −0.096 | −0.044 | −0.159 | 88, 60 | 0.56 |
| Tilt 50 Hz | 3 × 3 | +0.070 | −0.038 | −0.091 | −0.050 | −0.173 | 77, 53 | 0.55 |
| Tilt 100 Hz | 3 × 3 | +0.073 | −0.033 | −0.112 | −0.049 | −0.174 | 66, 64 | 0.54 |
| Tilt 200 Hz | 3 × 3 | +0.057 | −0.004 | −0.208 | −0.050 | −0.173 | 8, 120 | 0.52 |

**Freezing.** Correlations before and after both depths of the lattice rise within 1.5 ms. The complete Hubbard model contains virtual pairs of an empty and a doubly occupied site, which hide the correlations before the freezing. On 3 × 3 sites the frozen state of the complete model has 74% (linear) or 81% (exponential) of the attraction that the Hamiltonian without doubly occupied sites gives at the end of the ramp. Of the repulsion it has 63% or 96% with the correction for the numbers of holes, and 65% or 89% without it. Without doubly occupied sites the freezing weakens the attraction by 9% to 18% on 3 × 3 sites and by 7% to 13% on 4 × 3 sites, so the effect depends little on the lattice.

| Lattice | Doubly occupied sites | State | Their share | (0,1) | (1,1) | (0,2) higher, corrected | (0,2) higher | Spins along | Spins across |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| 3 × 3 | left out | End of the ramp |  | +0.075 | −0.025 | −0.042 | −0.103 | −0.154 | −0.274 |
| 3 × 3 | left out | Frozen linearly |  | +0.068 | −0.019 | −0.047 | −0.110 | −0.150 | −0.276 |
| 3 × 3 | left out | Frozen exponentially |  | +0.062 | −0.013 | −0.048 | −0.114 | −0.146 | −0.277 |
| 3 × 3 | left out | 20 ms later |  | +0.084 | −0.024 | −0.044 | −0.121 | −0.137 | −0.285 |
| 3 × 3 | left out | 20 ms later, frozen linearly |  | +0.074 | −0.017 | −0.041 | −0.118 | −0.136 | −0.283 |
| 3 × 3 | left out | 20 ms later, frozen exponentially |  | +0.066 | −0.012 | −0.039 | −0.115 | −0.136 | −0.282 |
| 4 × 3 | left out | End of the ramp |  | +0.108 | −0.004 | −0.044 | −0.128 | −0.152 | −0.300 |
| 4 × 3 | left out | Frozen linearly |  | +0.101 | +0.003 | −0.051 | −0.137 | −0.147 | −0.303 |
| 4 × 3 | left out | Frozen exponentially |  | +0.094 | +0.008 | −0.053 | −0.144 | −0.142 | −0.305 |
| 4 × 3 | left out | 20 ms later |  | +0.108 | −0.002 | −0.054 | −0.173 | −0.115 | −0.321 |
| 4 × 3 | left out | 20 ms later, frozen linearly |  | +0.097 | +0.005 | −0.050 | −0.168 | −0.115 | −0.319 |
| 4 × 3 | left out | 20 ms later, frozen exponentially |  | +0.088 | +0.009 | −0.048 | −0.164 | −0.114 | −0.318 |
| 3 × 3 | included | End of the ramp | 1.2% | +0.014 | +0.001 | +0.018 | +0.002 | −0.151 | −0.236 |
| 3 × 3 | included | Frozen linearly | 0.3% | +0.055 | −0.012 | −0.027 | −0.068 | −0.147 | −0.251 |
| 3 × 3 | included | Frozen exponentially | 0.1% | +0.061 | −0.010 | −0.040 | −0.092 | −0.143 | −0.255 |

**Preparation and visible hops together.** Mean difference to the experiment two chains apart, over the six dopings from 15.6% to 24.8%, for the model with the hopping, if half of the virtual hops are visible and only a part of the correlations exists. The parts are those of Table S2 of the [details](details.md). The change by visible hops belongs to thermal equilibrium.

| Part of the correlations | $T=0.40t_x$ | $T=0.33t_x$ |
|---|---:|---:|
| Part formed at the end of the ramp | −0.017(6) | −0.022(6) |
| The same after the freezing | −0.015(6) | −0.019(6) |

**Other values of the coupling.** Thermal states on 4 × 3 sites with a hole density of 14%. The hopping over two chains changes by the same factor as $J_y$.

| $J_y/t_x$ | $T/t_x$ | (0,1) | (0,2) higher | Spins along | Spins across | Ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 0.40 | 0.40 | +0.050 | −0.060 | −0.076 | −0.204 | 0.37 |
| 0.61 | 0.40 | +0.085 | −0.159 | −0.069 | −0.311 | 0.22 |
| 0.79 | 0.40 | +0.115 | −0.272 | −0.061 | −0.387 | 0.16 |
| 0.40 | 0.33 | +0.054 | −0.077 | −0.090 | −0.243 | 0.37 |
| 0.61 | 0.33 | +0.092 | −0.203 | −0.078 | −0.361 | 0.22 |
| 0.79 | 0.33 | +0.124 | −0.336 | −0.067 | −0.437 | 0.15 |

**Spins.** Mean correlation of neighbouring spins at the dopings between 18% and 24%, normalized as in the article. The measured values were read from Fig. S2.

| Model | $T/t_x$ | Along | Across | Ratio |
|---|---:|---:|---:|---:|
| Measured |  | −0.080 | −0.207 | 0.38 |
| Exchange only | 0.40 | −0.059 | −0.253 | 0.23 |
| Exchange only | 0.33 | −0.064 | −0.283 | 0.23 |
| Exchange and hopping | 0.40 | −0.058 | −0.240 | 0.24 |
| Exchange and hopping | 0.33 | −0.064 | −0.271 | 0.23 |
