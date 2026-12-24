# Panel by panel

This file adds the numbers behind Figs. 1 to 3 of `paper/report.md`. Figure, table and section numbers with S are those of arXiv:2511.02125v3. All values are per site, and times are in units of $1/t$. A number in parentheses is the standard error of the last two digits. Errors of differences are added in quadrature. The numbers come from the tables in `data/`, and `code/figure-reproduction/checks.py` tests them.

## Staggered sum and η pairing

The operator of η pairing is $\eta=\sum_is_ic_{i\downarrow}c_{i\uparrow}$ with the sign $s_i=(-1)^{x_i+y_i}$. Its strength is

$$
e=\frac{\langle\eta^\dagger\eta\rangle}{N}=\frac1N\sum_{ij}s_is_j\langle\Delta_i^\dagger\Delta_j\rangle=d+\frac12\sum_{(x,y)\neq(0,0)}(-1)^{x+y}P(x,y).
$$

The terms with $i=j$ give the doublon density $d$, and the others $-1/2$ of the staggered sum. The staggered sum therefore equals $2(d-e)$, with these consequences:

- It cannot exceed $2d$, because $e$ is not negative.
- In a completely random state $\langle\Delta_i^\dagger\Delta_j\rangle$ vanishes for $i\neq j$. Then $e=d=1/4$, and the staggered sum is zero.
- The repulsion and the plain hopping between nearest neighbours conserve $\eta^\dagger\eta$. In a continuous evolution only a field changes $e$. The circuit changes it also without a field, because in each half of a hopping step the electrons with opposite spins hop on different plaquettes.

The paper itself contains an indication that η pairing is weak. The operator in its Eq. (S109) is $-(\eta+\eta^\dagger)$, and with one electron per site the variance of this operator is $2eN$. Section S11.6 finds that the variance is smaller on the device than for random outcomes, for which $e=1/4$.

The positive correlation between nearest neighbours before the pulse follows from a single hop. It turns a singlet on the sites $i$ and $j$ into the sum of a pair on $i$ and a pair on $j$ with equal signs, so that $\langle\Delta_i^\dagger\Delta_j\rangle>0$.

## Averages against time · Figs. 1(g) and S19, Table S4

**Published:** The raw staggered sum increases during the pulse and decreases in the two steps after it, which the paper describes as a relaxation. The mitigated values are higher and have larger errors. The paper notes that the doublon density after the pulse exceeds the value 1/4 of a random state.

| Quantity | Time | Raw | Mitigated | Exact circuit | Without light | 12 steps |
|---|---:|---:|---:|---:|---:|---:|
| Staggered sum | 0 | 0.0500(48) | 0.0732(93) | 0.074 | 0.074 | 0.074 |
|  | 0.75 | 0.266(25) | 0.424(86) | 0.384 | 0.250 | 0.137 |
|  | 1.125 | 0.115(39) | 0.18(14) | 0.305 | 0.268 | 0.268 |
|  | 1.5 | 0.132(43) | 0.54(20) | 0.282 | 0.236 | 0.224 |
| Doublon density | 0 | 0.0475(15) | 0.0378(32) | 0.040 | 0.040 | 0.040 |
|  | 0.75 | 0.2788(24) | 0.2920(81) | 0.292 | 0.160 | 0.191 |
|  | 1.125 | 0.2565(31) | 0.252(12) | 0.263 | 0.170 | 0.257 |
|  | 1.5 | 0.2589(32) | 0.261(14) | 0.262 | 0.157 | 0.235 |
| Strength of η pairing $e$ | 0 | 0.0225(23) |  | 0.003 | 0.003 | 0.003 |
|  | 0.75 | 0.146(12) |  | 0.100 | 0.034 | 0.122 |
|  | 1.125 | 0.199(19) |  | 0.111 | 0.036 | 0.122 |
|  | 1.5 | 0.193(22) |  | 0.121 | 0.039 | 0.123 |
| Part from nearest neighbours | 0 | 0.0540(35) |  | 0.070 | 0.070 | 0.070 |
|  | 0.75 | 0.148(12) |  | 0.148 | 0.178 | 0.052 |
|  | 1.125 | −0.008(17) |  | 0.025 | 0.180 | 0.077 |
|  | 1.5 | −0.001(17) |  | 0.034 | 0.157 | 0.094 |
| Part from distance two | 0 | −0.0007(35) |  | 0.004 | 0.004 | 0.004 |
|  | 0.75 | 0.114(18) |  | 0.195 | 0.026 | 0.080 |
|  | 1.125 | 0.071(23) |  | 0.153 | 0.051 | 0.171 |
|  | 1.5 | 0.088(23) |  | 0.149 | 0.051 | 0.097 |
| Part beyond distance two | 0 | −0.0035(38) |  | 0.000 | 0.000 | 0.000 |
|  | 0.75 | 0.003(23) |  | 0.041 | 0.046 | 0.004 |
|  | 1.125 | 0.052(38) |  | 0.127 | 0.038 | 0.020 |
|  | 1.5 | 0.046(35) |  | 0.099 | 0.028 | 0.033 |

**Exact circuit:** It lies outside the error bars of all eight raw values of the staggered sum and the doublon density, for the last doublon density only just. Of the eight mitigated values it misses only the last staggered sum, by 1.3 error bars.

**Circuit without light:** The staggered sum is 65% of that of the exact circuit after the pulse, and 88% and 84% of it one and two steps later. Its increase during the pulse is 57% of that with light. The mitigated staggered sums at these three times differ from this circuit by 2.0, 0.7 and 1.5 error bars. The mitigated doublon densities lie 16, 7 and 7 error bars above it, and the raw doublon density after the pulse lies 12 standard errors above 1/4.

**Initial value:** One and two steps after the pulse, the raw staggered sum lies 1.7 and 1.9 standard errors above the raw value before the pulse.

**Strength of η pairing:** The measured and the calculated states have $e\lt d$ at all four times. After the first step of the pulse, which the device did not measure, the exact circuit has a staggered sum of $-0.008$ and $e=0.201$. The increase of the raw $e$ is not evidence for the light by itself, because noise moves $e$ towards 1/4. After the pulse, $e$ of the exact circuit grows from 0.100 to 0.121 without a field. This is an effect of the long steps. In 12 steps it changes only from 0.122 to 0.123.

**Pulse in 12 steps:** After the pulse the averages oscillate. The doublon density varies between 0.19 and 0.29, the staggered sum between 0.14 and 0.33, and the part from nearest neighbours between $-0.01$ and 0.19. Without light the doublon density stays between 0.05 and 0.06, and the staggered sum between 0.10 and 0.11. If the steps are halved again, the staggered sum changes by at most 0.0037 at the four measured times.

## Distance between the pairs · Figs. 1(g) and S20(c)

**Published:** Fig. 1(g) shows $P(x,y)$ for every displacement, and Fig. S20(c) its staggered sum, smoothed over the distance. The paper concludes that the correlation is short-ranged directly after the pulse and spreads over the lattice in the next steps. We sum the released values over the displacements with $|x|+|y|=1$, with $|x|+|y|=2$ and beyond, without smoothing.

**Exact circuit:** After the pulse the calculated part from nearest neighbours agrees with the raw value, and the raw part from distance two is 0.59 of the calculated one. One factor for both parts does not describe the noise at this time, with a chi-square of 11.2 for one degree of freedom.

**Circuit without light:** The raw part from distance two lies 5.0 standard errors above this circuit after the pulse, and 0.9 and 1.6 one and two steps later. The raw part from nearest neighbours lies 10.9 and 9.1 standard errors below it one and two steps after the pulse. A common factor for both parts does not explain these two times. It leaves a chi-square of 9.8 and 13.8, against 1.2 and 1.4 for the exact circuit, for one degree of freedom. The fits neglect the correlation between the errors of the two parts.

**Single displacements:** The table gives $P(x,y)$ directly after the pulse, with the field along the diagonal $(1,1)$.

| Displacement | Raw | Exact circuit, 4 × 4 | Exact circuit, tilted | Without light, 4 × 4 | Without light, tilted | 12 steps |
|---|---:|---:|---:|---:|---:|---:|
| $(1, 0)$ | 0.0348(53) | 0.0369 | 0.0372 | 0.0450 | 0.0426 | 0.0130 |
| $(0, 1)$ | 0.0393(49) | 0.0369 | 0.0371 | 0.0450 | 0.0451 | 0.0132 |
| $(1, 1)$ | −0.0176(52) | −0.0332 | −0.0331 | −0.0075 | −0.0070 | −0.0063 |
| $(1, -1)$ | −0.0389(49) | −0.0456 | −0.0450 | −0.0075 | −0.0070 | −0.0284 |
| $(2, 0)$ | 0.0015(51) | −0.0180 | −0.0106 | 0.0029 | −0.0016 | −0.0041 |
| $(0, 2)$ | −0.0022(52) | −0.0180 | −0.0181 | 0.0029 | 0.0033 | −0.0045 |

The direction of the field also shows between the two diagonals. The correlation is more negative across the field than along it, by 0.0214(71) in the raw data and by 0.012 in the exact circuit. Without light the two diagonals are equivalent.

**Larger distances:** The raw part beyond distance two grows by 0.049(45) and 0.043(42) in one and two steps after the pulse, about one standard error. In the calculation it grows only with light. Our lattices hardly reach this distance, so we do not judge this part. The paper compares nearest neighbours with all larger distances together. The part from all larger distances is 0.117(25), 0.123(39) and 0.134(40) in the raw data at the three times, so its growth is much smaller than the error. In the exact circuit it is 0.236, 0.280 and 0.248, and without light 0.072, 0.088 and 0.079. It grows a little in both.

**Loss at nearest neighbours:** In the exact circuit the part from nearest neighbours falls from 0.148 to 0.025 in the first step after the pulse. Without light it stays at 0.178 and 0.180. In 12 steps with light it oscillates (see above). At the two later times it is then 0.077 and 0.094, more than the 0.052 directly after the pulse.

**Limits:** A site has eight others at distance two on the 6 × 6 lattice, six on the 4 × 4 lattice and seven on the tilted one. One and two steps after the pulse, the parts from distance two on our two lattices differ by 0.020 and 0.019, almost as much as the error bars of the measurement. Without light the part from distance two reaches 0.114 after the first step, so it separates the two circuits at the measured times and not at every time.

## Field along one axis · Fig. S20(b)

**Published:** Section S11.3 finds that the correlation increases only along the field, about twice as much as for the field along the diagonal. It concludes that the increase "is not just due to time evolution under the $H$, but requires this light pulse to occur".

The table gives the pair correlation between nearest neighbours with the field along $x$. The calculated values belong to the end of the pulse, except for the prepared state. Without light, the two directions are $x$ and $y$.

| | Along the field | Across the field |
|---|---:|---:|
| Raw value before the pulse | 0.0102(12) | 0.0168(14) |
| Raw value after the pulse | 0.0702(45) | −0.0068(45) |
| Prepared state | 0.0174 | 0.0174 |
| Exact circuit | 0.0949 | 0.0008 |
| Circuit without light | 0.0438 | 0.0451 |
| Pulse in 12 steps | 0.0255 | 0.0036 |
| 12 steps without light | 0.0212 | 0.0211 |

**Exact circuit:** It has the pattern of the device, with a larger correlation along the field. The correlation along the field is 2.6 times that for the diagonal field, and 1.9 times in the raw data.

**Circuit without light:** Along the field the raw value lies 5.9 standard errors above this circuit, which noise cannot explain. Across the field it lies 11.5 standard errors below. This number alone is not evidence, because noise also lowers correlations. The difference between the two directions is 0.0770(64) after the pulse and only −0.0065(18) before it.

The pattern does not test how the correlation changes without a field, because the bonds across the field belong to the same interacting state. In the calculation the field lowers the correlation across it, from 0.045 without light to 0.001.

**Other averages:** The released shots for this field also give the other averages, which the report does not use.

| Quantity | Raw | Exact circuit | Without light | 12 steps |
|---|---:|---:|---:|---:|
| Staggered sum | 0.214(21) | 0.293 | 0.250 | 0.091 |
| Doublon density | 0.2370(22) | 0.240 | 0.160 | 0.138 |
| Strength of η pairing $e$ | 0.130(10) | 0.093 | 0.034 | 0.092 |
| Part from nearest neighbours | 0.127(12) | 0.191 | 0.178 | 0.058 |
| Part from distance two | 0.020(17) | 0.089 | 0.026 | 0.034 |
| Part beyond distance two | 0.068(21) | 0.013 | 0.046 | −0.001 |

The doublon density again lies far above the circuit without light. The part from distance two does not: its raw value lies 4.0 standard errors below the exact circuit and agrees with the circuit without light. For the field along $x$, this part is therefore no evidence for the light, and the noise reduces it much more than the part from nearest neighbours.

## Number of time steps · Fig. 3 of the report

The pulse is divided into 2 to 24 equal steps. All values belong to the end of the pulse.

| Quantity | Light | 2 | 3 | 4 | 6 | 12 | 24 |
|---|---|---:|---:|---:|---:|---:|---:|
| Staggered sum | on | 0.384 | 0.148 | 0.156 | 0.142 | 0.137 | 0.136 |
|  | off | 0.250 | 0.181 | 0.146 | 0.122 | 0.110 | 0.107 |
| Doublon density | on | 0.292 | 0.216 | 0.199 | 0.193 | 0.191 | 0.190 |
|  | off | 0.160 | 0.101 | 0.079 | 0.066 | 0.058 | 0.057 |
| Strength of η pairing $e$ | on | 0.100 | 0.142 | 0.121 | 0.122 | 0.122 | 0.122 |
|  | off | 0.034 | 0.011 | 0.007 | 0.005 | 0.003 | 0.003 |
| Part from nearest neighbours | on | 0.148 | 0.102 | 0.078 | 0.061 | 0.052 | 0.051 |
|  | off | 0.178 | 0.152 | 0.119 | 0.097 | 0.085 | 0.082 |
| Part from distance two | on | 0.195 | 0.044 | 0.076 | 0.077 | 0.080 | 0.081 |
|  | off | 0.026 | 0.017 | 0.017 | 0.017 | 0.017 | 0.017 |

With 24 steps the doublon density without light rises only from 0.040 to 0.057. The larger rise in two steps, to 0.160, is an effect of the step length.

The staggered sum also rises without light for every number of steps. In 24 steps this rise is 19% of the one in two steps, but still 54% of the rise with light. Directly after the pulse, the staggered sum is thus a weak indicator of the light for short steps too.

The next table gives the staggered sum one and two steps after the pulse. The circuits with three steps have no value at the first of these times. At the second one they give 0.203 with light and 0.162 without. With 24 steps it is 87% and 79% of the value with two steps, compared with 35% directly after the pulse. The rise without light is then 14% and 24% of the rise with light, compared with 84% and 78% in two steps. For short steps the staggered sum is therefore a better indicator of the light at these times.

| Time | Light | 2 | 4 | 6 | 12 | 24 |
|---:|---|---:|---:|---:|---:|---:|
| 1.125 | on | 0.305 | 0.308 | 0.283 | 0.268 | 0.265 |
|  | off | 0.268 | 0.129 | 0.111 | 0.102 | 0.100 |
| 1.5 | on | 0.282 | 0.232 | 0.226 | 0.224 | 0.223 |
|  | off | 0.236 | 0.131 | 0.117 | 0.111 | 0.109 |

## Sign of the hopping after the pulse · Section S9

Section S9 keeps the vector potential at $A=\pi$ after the pulse, so that every hop keeps the factor $e^{i\pi}=-1$. The text says that there is then no Peierls phase in the system. The factor can be removed by changing the sign of the electron operators on one sublattice. This change leaves $P(x,y)$ as it is but reverses the sign of the hopping. The sign therefore matters for the later evolution of a given state. The released circuits use the original sign $+t$. Panel (h) of Fig. S24 confirms it with an exact value one step after the pulse, $P(2,0)=-0.0191294$ on the 4 × 4 lattice. For the same site and boundaries, a separate program gives this number with $+t$ and $-0.0226186$ with $-t$ (see `supplementary/checks.md`). The table gives the staggered sum for both signs, with the light on.

| Steps in the pulse | Hopping after the pulse | Time 1.125 | Time 1.5 |
|---|---|---:|---:|
| Two steps | $+t$ | 0.305 | 0.282 |
|  | $-t$ | 0.215 | 0.244 |
| 12 steps | $+t$ | 0.268 | 0.224 |
|  | $-t$ | 0.108 | 0.092 |

## Prepared state · Fig. 1(d)

The energy per site minus $U/4$ is $-2.4588t$, the mean over both lattices and all boundary conditions (`data/prepared.csv`). The paper reports $-2.36(2)t$ raw and $-2.43(4)t$ mitigated on 36 sites, and quotes a ground-state energy of about $-2.5278t$. The prepared state is therefore not the ground state.
