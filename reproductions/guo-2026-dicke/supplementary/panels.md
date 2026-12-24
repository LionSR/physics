# Figure by figure

This file adds the numbers behind `paper/report.md`. Figure names are those of arXiv:2603.27627v3. "From $-x$" means spins that start along $-x$. The calculations use the printed inputs and the approximate treatment of the vibration, unless something else is said. Deviations of the mean spin are averaged over the 17 times and the three components, and given in units of the median error bar of all 51 values, 0.024 from $-x$ and 0.020 from $-y$. The median error bars of $\langle\sigma^x\rangle$, $\langle\sigma^y\rangle$ and $\langle\sigma^z\rangle$ alone are 0.024, 0.026 and 0.018 from $-x$, and 0.020, 0.022 and 0.019 from $-y$. Numbers in brackets are standard errors of the last digits. `code/figure-reproduction/checks.py` prints the numbers that are not in the tables.

## Mean spin · Figs. 1(c, d) and 8

**Published:** The two figures show the same measured values at 17 times from 0 to 4 ms, with 200 repetitions. From $-x$, $\langle\sigma^z\rangle$ falls to $-0.45$ at 1.5 ms and returns to $-0.02$ at 4 ms. From $-y$ it falls to $-0.88$ at 1.25 ms and returns to $-0.19$. The published curves for one, two and three groups have $\chi^2$ of 6,909, 3,688 and 2,914 from $-x$, and 6,689, 2,543 and 2,040 from $-y$.

**Equal couplings:** At 4 ms $\langle\sigma^z\rangle$ is $-0.83$ from $-x$ and $-0.71$ from $-y$. The mean deviations are 8.6 and 9.9 error bars, and 4 and 5 of the 51 values lie within the error bar. $\chi^2$ is 7,068 and 6,118.

**Two groups:** At 4 ms $\langle\sigma^z\rangle$ is $-0.09$ from $-x$ and $+0.02$ from $-y$. The mean deviations are 6.6 and 5.5 error bars, and 6 and 11 values lie within the error bar. $\chi^2$ is 4,296 and 2,353. From $-y$ the last value has the wrong sign. With the inputs of the published curves it is $-0.05$.

**Three groups:** At 4 ms $\langle\sigma^z\rangle$ is $-0.11$ from $-x$ and $+0.09$ from $-y$. The mean deviations are 5.3 and 5.7 error bars, and 6 and 10 values lie within the error bar. $\chi^2$ is 3,189 and 2,272. With the inputs of the published curves the last values are $-0.10$ and $-0.07$.

**Individual couplings:** With the mean phases of three groups, $\langle\sigma^z\rangle$ at 4 ms is $-0.17$ from $-x$ and $+0.13$ from $-y$. The mean deviations are 5.0 and 5.0 error bars, and 4 and 12 values lie within the error bar. $\chi^2$ is 2,904 and 1,844. Without phases it is 2,679 and 1,643, and with the opposite phases and a field of 85 Hz 2,445 and 1,760. These differences are small compared with the deviations that remain, so they do not show which phases are right.

**Open:** Three components pass zero between 1 and 2 ms in the experiment, and later in all calculations. The table gives the times in ms from a linear interpolation between neighbouring values. The ranges contain all sets of inputs, the exact calculation and the published curves.

| Component | Experiment | Equal couplings | Two groups | Three groups | Individual couplings |
|---|---:|---:|---:|---:|---:|
| $\langle\sigma^x\rangle$ from $-x$ | 1.81(3) | 1.98 to 2.02 | 2.10 to 2.17 | 2.12 to 2.17 | 2.11 to 2.14 |
| $\langle\sigma^y\rangle$ from $-x$ | 1.43(2) | 1.64 to 1.66 | 1.63 to 1.73 | 1.62 to 1.72 | 1.65 to 1.70 |
| $\langle\sigma^y\rangle$ from $-y$ | 1.43(2) | 2.42 to 2.71 | 1.90 to 2.15 | 1.88 to 2.13 | 1.90 to 2.16 |

**Limits:** At time zero the measured mean spin is 0.99 instead of 1 along the initial axis, and it has components of up to 0.03 along the other axes. The error bars are small, so this time alone contributes 80 and 83 to the $\chi^2$ of every model.

## Running averages · Figs. 1(e, f)

**Published:** The panels show averages over all times up to the present one. The authors use them because they are less sensitive to changes of the parameters.

**This comparison:** The averages for equal couplings, two groups and three groups are in `data/echo.csv`. They hide a part of the deviations. With two groups the mean deviation falls from 0.157 to 0.055 from $-x$ and from 0.108 to 0.030 from $-y$. With equal couplings it falls from 0.207 to 0.091 and from 0.194 to 0.072. The averages contain the same data as Figs. 1(c, d) and are therefore no additional test.

## Total spin · Fig. 1(g)

**Published:** The paper shows the measured total spin without a calculated curve. The values here come from the released second moments, which have no errors. In the plot of the paper the error bars are 0.015 to 0.03 after 1 ms. The total spin starts at 0.98 and ends at 0.633 from $-x$ and 0.596 from $-y$.

**All models:** The table gives the total spin at 4 ms. "Exact" means without the approximation for the vibration.

| Model | Inputs | From $-x$ | From $-y$ |
|---|---|---:|---:|
| Experiment | | 0.633 | 0.596 |
| Equal couplings | any | 1 | 1 |
| Two groups | printed | 0.671 | 0.258 |
| Two groups, exact | printed | 0.710 | 0.280 |
| Two groups, exact | published curves | 0.710 | 0.276 |
| Three groups | printed | 0.449 | 0.273 |
| Three groups, exact | printed | 0.444 | 0.288 |
| Three groups, exact | published curves | 0.498 | 0.262 |
| Individual couplings | mean phases of three groups | 0.357 | 0.338 |
| Individual couplings | no phases | 0.375 | 0.347 |
| Individual couplings | opposite phases, 85 Hz | 0.374 | 0.288 |

From $-x$ the total spin of every model is on average too high between 1.25 and 1.75 ms. With unequal couplings the mean difference is 0.16 to 0.20 with the printed sign of the phases, 0.13 without phases, and 0.06 to 0.09 with the opposite sign. From $-y$ the total spin of every model with unequal couplings is too low between 3 and 4 ms, by 0.18 to 0.28 on average.

**The last time from $-y$:** For two groups the approximate calculation gives 0.258 at 4 ms, 0.339 below the experiment. An exact calculation of this single value gives 0.280481, so the approximation explains only 0.023 of the difference. The earlier version of this comparison ended with this single value and left all other times open. `data/explicit.csv` now contains the exact solution for both initial states, all 17 times and one, two and three groups. The approximation changes the total spin by at most 0.039 at any time. The remaining difference of 0.316 therefore belongs to the model with two groups and its inputs. Three groups and individual couplings do not remove it.

**Two halves:** In the model with two groups, solved exactly for the printed inputs, the mean spins of the two halves enclose an angle of 65 degrees from $-x$ and of 136 degrees from $-y$ at 4 ms. With $\mathbf S_1$ and $\mathbf S_2$ for the spins of the halves,

$$
\langle S^2\rangle=\langle S_1^2\rangle+\langle S_2^2\rangle+2\langle\mathbf S_1\cdot\mathbf S_2\rangle .
$$

The first two terms are constant, so only the last one can fall. If it is replaced by $2\langle\mathbf S_1\rangle\cdot\langle\mathbf S_2\rangle$, the total spin at 4 ms is 0.697 and 0.315, close to the exact 0.710 and 0.280. The difference is at most 0.041 at all times. The directions of the mean spins therefore explain the fall of the total spin. With the inputs of the published curves the angles are 64 and 157 degrees.

## Second measurement · Figs. 2(i, j)

**Published:** The panels show the distributions of the three components of the collective spin of 60 ions that start along $+x$ and $+y$. The released files also contain the mean spin with errors and the second moments at the same 17 times as before, again with 200 repetitions (`data/second60.csv`). The paper gives a field of 0.09 kHz and no detuning for these panels. It does not say whether the calibration of the couplings in Fig. 7 also belongs to them. We assume the detuning and the couplings of the first measurement. It shows no calculation, because one, two or three groups "will deviate significantly from the experimental results".

**Signs of the axes:** The name of the file for the second initial state says $-y$, but the first value of $\langle\sigma^y\rangle$ is $+0.998$, and the caption of the paper says $+y$. We tested the signs with the first 0.75 ms. We reversed the measured components in all possible ways and fitted the field and a common factor of the couplings, without phases (`data/early.csv`, here for a detuning of 0.5 kHz). The field and the detuning keep their signs, because a reversed field acts like reversed $x$ and $y$ components, and a reversed detuning like a reversed $x$ component. If one or two components are reversed, $\chi^2$ of the joint fit to the 24 values of both initial states is above 4,000, and the field or the factor ends at the lower limit of the fit, 50 Hz or 0.3. In a test of the audit, smaller values did not bring it below 3,600 (`supplementary/audit.md`). With the signs as released it is 258, and both initial states give a similar factor, 0.919(9) from $+x$ and 0.942(11) from $+y$. With all signs reversed it is 563, and the factors are 0.919(9) and 1.27(2). Each initial state alone does not decide, because its $\chi^2$ is slightly lower with all signs reversed, 179 and 46 instead of 184 and 70. But the couplings are the same for both states, so we use the signs as released. Fits of the audit to all times confirm them (`supplementary/audit.md`).

**First 0.75 ms:** The same fit gives a field of 90.2(6) Hz for the first measurement and of 101.5(6) Hz for the second. Other detunings between 0.4 and 0.6 kHz change this by at most 0.3 Hz. The factor of the couplings is 0.97 to 1.03 for the first measurement and 0.91 to 0.98 for the second. The errors in brackets are only statistical. $\chi^2$ is 231 to 330 for the 24 values. About half of it comes from time zero, where the measured spins do not point exactly along the axis. The rest still shows that the model does not describe even these early times within the error bars. The measured spins themselves show the same difference. In the first half millisecond the spins that start along $y$ turn around $x$ by 0.573 rad in the first measurement and by 0.640 rad in the second. In the model this turn comes almost only from the field.

**All times:** The table gives the mean deviation of the mean spin in error bars, $\chi^2$ for the 51 values, and the total spin at 4 ms. Groups are calculated exactly. The median error bar is 0.022 for both initial states.

| Model | Inputs | Error bars from $+x$ | From $+y$ | $\chi^2$ from $+x$ | From $+y$ | Total spin at 4 ms from $+x$ | From $+y$ |
|---|---|---:|---:|---:|---:|---:|---:|
| Experiment | | | | | | 0.680 | 0.788 |
| Equal couplings | printed | 14.2 | 11.4 | 11,775 | 9,619 | 1 | 1 |
| Two groups | printed | 8.4 | 9.8 | 6,327 | 7,462 | 0.137 | 0.731 |
| Two groups | published curves | 8.1 | 10.6 | 5,736 | 8,314 | 0.143 | 0.602 |
| Three groups | printed | 7.9 | 8.6 | 5,396 | 5,967 | 0.187 | 0.452 |
| Three groups | published curves | 7.2 | 9.2 | 4,392 | 6,454 | 0.165 | 0.496 |
| Individual couplings | mean phases of three groups | 8.2 | 8.1 | 5,798 | 5,722 | 0.251 | 0.435 |
| Individual couplings | no phases | 7.7 | 8.2 | 5,153 | 5,680 | 0.261 | 0.389 |
| Individual couplings | opposite phases, 85 Hz | 7.6 | 8.7 | 4,784 | 6,007 | 0.202 | 0.403 |

**Adjusted inputs:** The fits change inputs of the model with individual couplings until it describes the mean spin and the total spin of one measurement best (Methods of the report). The table shows the fits of the three constants and of all seven inputs, for the three assumptions about the phases. "Factor" multiplies all couplings, and "differences" multiplies their distances from the mean. The fluctuations are standard deviations from one repetition to the next, relative to the mean for the field and the couplings. The last two columns are averages over both initial states, as in Table 2 of the report. `data/fits.csv` contains all fits, and `data/fitted_curves.csv` their curves.

| Measurement | Phases | Adjusted | Field (Hz) | Factor | Detuning (kHz) | Differences | Fluctuation of the field | Fluctuation of the couplings | Fluctuation of the detuning (kHz) | Mean spin (error bars) | Total spin |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| first | printed sign | three constants | 89.6 | 1.02 | 0.57 |  |  |  |  | 5.0 | 0.10 |
| first | none | three constants | 90.5 | 0.99 | 0.54 |  |  |  |  | 4.9 | 0.10 |
| first | opposite sign | three constants | 90.1 | 0.98 | 0.51 |  |  |  |  | 4.5 | 0.10 |
| second | printed sign | three constants | 97.0 | 0.90 | 0.62 |  |  |  |  | 4.7 | 0.13 |
| second | none | three constants | 96.4 | 0.89 | 0.61 |  |  |  |  | 4.9 | 0.11 |
| second | opposite sign | three constants | 96.2 | 0.90 | 0.62 |  |  |  |  | 5.1 | 0.12 |
| first | printed sign | all seven | 89.6 | 1.11 | 0.52 | 0.43 | 12.5% | 2.7% | 0.28 | 2.3 | 0.05 |
| first | none | all seven | 89.5 | 1.09 | 0.53 | 0.62 | 16.1% | 0.0% | 0.26 | 2.3 | 0.06 |
| first | opposite sign | all seven | 89.9 | 1.10 | 0.50 | 0.59 | 14.0% | 0.2% | 0.27 | 1.9 | 0.06 |
| second | printed sign | all seven | 99.5 | 1.00 | 0.64 | 0.47 | 0.0% | 4.9% | 0.19 | 3.3 | 0.04 |
| second | none | all seven | 99.2 | 0.98 | 0.64 | 0.51 | 6.8% | 6.5% | 0.20 | 3.4 | 0.04 |
| second | opposite sign | all seven | 99.0 | 0.99 | 0.63 | 0.46 | 4.4% | 7.4% | 0.20 | 3.5 | 0.04 |

- **Constants.** In the second measurement the field rises to 96 or 97 Hz, the couplings fall to about 0.9 of the calibrated values and the detuning rises to about 0.62 kHz. In the first measurement only the detuning changes by more than 3%, to between 0.51 and 0.57 kHz.
- **Constants and fluctuations.** The fits choose fluctuations of the field by 21 to 31% and of the detuning by 0.07 to 0.16 kHz, and almost none of the couplings (below 0.3%). From 3 ms on the total spin remains too small. On average it is too small by 0.20 to 0.23 from $-x$, 0.07 to 0.10 from $-y$, 0.31 to 0.32 from $+x$ and 0.06 to 0.07 from $+y$.
- **Constants and differences.** Without fluctuations the fits choose 67 to 87% of the calibrated differences. The total spin comes closer, but the mean spin still deviates by about five error bars.
- **All seven inputs.** Of the 51 values of the mean spin, 12 to 14 lie within the error bars from $-x$, 9 to 18 from $-y$, 8 to 11 from $+x$ and 6 to 8 from $+y$. The two measurements agree on the differences between the couplings, but not on the fluctuations. The fitted fluctuations are therefore no measurement of the real ones.

The next table gives the angle in degrees between the mean spins of the strongly and the weakly coupled half at 4 ms. The ranges contain the three assumptions about the phases.

| Inputs | From $-x$ | From $-y$ | From $+x$ | From $+y$ |
|---|---:|---:|---:|---:|
| Printed | 76 to 83 | 90 to 98 | 112 to 126 | 57 to 65 |
| Three constants adjusted | 88 to 93 | 77 to 101 | 89 to 91 | 36 to 39 |
| All seven adjusted | 30 to 41 | 47 to 56 | 54 to 65 | 17 to 29 |

**Limits:** The model does not describe the data within their error bars, so we give no statistical errors of the fitted inputs. The weight of the total spin in the fits is our choice. The fits cannot tell smaller differences between the couplings from another process with a similar effect.

## Couplings of the single ions · Fig. 7

**Published:** Fig. 7(a) shows the couplings as colors, and Figs. 7(b, c) show which ions belong to which group. The text gives the mean and the standard deviation of the couplings in each group.

**Reading:** The table compares the values read from the image with the printed ones, in kHz. The mean of all ions is 0.161, and the paper prints 0.16.

| Group | Mean, read | Mean, printed | Standard deviation, read | Standard deviation, printed |
|---|---:|---:|---:|---:|
| Strong half | 0.228 | 0.23 | 0.060 | 0.06 |
| Weak half | 0.093 | 0.09 | 0.027 | 0.03 |
| Strong third | 0.260 | 0.26 | 0.046 | 0.05 |
| Middle third | 0.144 | 0.14 | 0.023 | 0.03 |
| Weak third | 0.078 | 0.07 | 0.017 | 0.02 |

**Limits:** The paper has no phases of the single ions. It gives their standard deviation within the groups, between $0.04\pi$ and $0.06\pi$. Our three assumptions leave this spread out. A test in the audit found that it changes the result by at most 0.05 (`supplementary/audit.md`).

## Crystal of 200 ions · Figs. 6 and 9

**Published:** In a second crystal the lasers are 0.5 kHz below the vibration. Figs. 9(b, c) show the total spin of all 200 ions for spins that start along $+x$ and $+y$, without calculated curves. We averaged the released single shots for 13 times up to 4.5 ms, which also give the mean spin (`data/crystal200.csv`). At time zero the total spin is 0.924(4) and 0.910(5) and not 1, so errors of the preparation and the detection are not negligible here.

**Initial states:** The paper calls them $+x$ and $+y$, and the names of the released files say $-x$ and $y$. The files contain an outcome $n$ of 0 or 1 for every ion. Two programs of the authors in the same release, for Figs. 1 and 2, count 1 as spin up, so the mean spin is the average of $2n-1$. With this rule the 10 ions of Fig. 2 start along $+x$ and $+y$, as its caption says, and the 200 ions start along $-x$ and $-y$. The calculation speaks for it as well. From $-y$ the mean deviations of $\langle\sigma^x\rangle$, $\langle\sigma^y\rangle$ and $\langle\sigma^z\rangle$ are 0.18, 0.08 and 0.04. From $+y$, compared with the opposite signs of all measured components, they are 0.29, 0.18 and 0.16. The audit found the same preference when it adjusted the field, the strength of the couplings and the detuning for each direction (`supplementary/audit.md`).

The names in the paper could follow from those of the files. The paper describes a negative detuning after the transformation $H\to-H^*$, which makes the detuning positive, keeps the states $\pm x$, exchanges $\pm y$ and reverses the field. A rotation by $\pi$ around $z$, which the paper does not mention, then restores the field. Both together turn $-x$ into $+x$ and keep $\pm y$. The single shots thus contradict the direction along $y$ in the paper and in the name of the file. For 10 ions and for the second measurement of the 60 ions, the file names say $-y$ and the values start along $+y$.

**Inputs:** The coupling of an ion is the product of the light shift in Fig. 6(a) and the vector of the vibration in Fig. 6(b), scaled to the printed mean of 0.13 kHz. The phases come from Fig. 6(d). The mean of $g_ie^{i\varphi_i}$ is then 0.119 kHz with a standard deviation of 0.131 kHz, and the paper prints 0.122 and 0.134.

**Individual couplings:** From $-y$ the calculation follows the measured $\langle\sigma^y\rangle$ and $\langle\sigma^z\rangle$. The measured $\langle\sigma^x\rangle$ stays below 0.15 in magnitude at all times, and the calculated one reaches 0.44. From $-x$ the same holds for $\langle\sigma^z\rangle$, with 0.15 and 0.45, and less clearly for $\langle\sigma^y\rangle$, with 0.20 and 0.34. The total spin deviates from the experiment by 0.08 from $-x$ and by 0.07 from $-y$ on average, and by more at single times. From $-x$ it falls to 0.074 at 4.125 ms, and the experiment gives 0.227(12). From $-y$ it is 0.310 at 4 ms, and the experiment gives 0.300(14) at 3.75 ms and 0.345(16) at 4.125 ms. But at 4.5 ms, the last time, it has risen to 0.722, and the experiment gives 0.398(17). A bond dimension of 6 instead of 4 also gives 0.310 at 4 ms.

**Sign of the phases:** The phase of the mean of $g_ie^{i\varphi_i}$ is $+0.57$ rad in the image and $-0.56$ rad in the text. For the other vibration of the paper it is $-2.12$ and $+2.29$ rad. A reason could be the transformation named above, which also reverses the phases (`supplementary/checks.md`). Our calculation has the negative detuning and the phases of the image. With the opposite sign of the phases the disagreement remains. The mean deviations of the total spin are then 0.08 from $-x$ and 0.05 from $-y$, $\langle\sigma^x\rangle$ from $-y$ reaches 0.42, and $\langle\sigma^z\rangle$ from $-x$ reaches 0.47.

**Two halves:** The single shots resolve every ion. The audit evaluated them separately for the strongly and the weakly coupled half of the ions. The mean spins of the halves turn apart by up to 126 degrees, as in the picture of Fig. 3 of the report, but the total spin of each half also falls (`supplementary/audit.md`). We have not compared this with a calculation.

**Limits:** We do not know the reason for the remaining disagreement. The couplings come from maps that we read from colors, and the calculation contains only one vibration. The bond dimension was varied for one initial state and one time.

## Not compared

The distributions of the collective spin (Fig. 2), all data for ten ions, the entropies of small groups of ions (Figs. 3 and 4) and the other values of Fig. 9 are not part of this comparison.
