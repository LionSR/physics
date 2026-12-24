# Checks and limits with their numbers

`code/figure-reproduction/checks.py` prints the numbers of this file, unless another program is named. "From $-x$" means spins that start along $-x$. "Exact" means without the approximation for the vibration.

## Checks

- **Published deviations.** `code/src/read_source_data.py` reads the released files. With the released curves and errors, $\chi^2$ for one, two and three groups is 6,909, 3,688 and 2,914 from $-x$, and 6,689, 2,543 and 2,040 from $-y$. The paper prints 6.9, 3.7, 2.9, 6.7, 2.5 and 2.0 thousand.
- **Axes of the released values.** For every value the released error is the root of the variance divided by 200, where the variance follows from the mean and the second moment of the same axis. With the second moments of two axes interchanged, some variances would be negative. The program stops if this test fails.
- **Two exact programs.** `code/src/explicit_endpoint.py` uses sparse matrix exponentials and shares no code with `code/src/explicit_oscillator.py`. For two groups from $-y$ at 4 ms their results differ by at most $2.4\cdot10^{-6}$. The total spin is 0.371896 with 24 levels of the vibration and 0.280481 with 64, 96 and 128 levels.
- **Settings of the exact program.** With `--steps 2`, which halves the time step, the mean spin changes by at most $5.0\cdot10^{-5}$ and the total spin by at most $2.4\cdot10^{-5}$ for the printed inputs. The last five of the 256 levels hold at most $10^{-8}$ of the population. The program prints this value.
- **Time step of the approximate program.** For one group, twice the 192 steps in 0.125 ms change the mean spin by at most $2.4\cdot10^{-5}$. For two groups, twice the 24 steps change it by at most $5.9\cdot10^{-4}$. For three groups, 12 steps and a bond dimension of 12 instead of 24 and 21 change it by up to 0.0021. One group needs the smaller steps, because 24 steps change the mean spin by up to 0.032.
- **Settings for individual couplings.** Without phases and from $-y$ the total spin at 4 ms is 0.3470. It is 0.3527 with a bond dimension of 8 instead of 4, 0.3466 with half the time step and 0.3469 with ten instead of six Krylov vectors.
- **Random trajectories.** `code/src/truncated_wigner.py check` compares them with the other methods at all 17 times and for all four initial states. For equal couplings they differ from the exact solution by at most 0.011 for the mean spin and by at most 0.001 for the total spin. For individual couplings they differ from the matrix product states by at most 0.030 and 0.025 with the printed phases, without phases and with the inputs of the published curves. With the fitted constants and with the fitted differences for the printed sign of the phases, the numbers are 0.031 and 0.026. Fluctuations cannot be tested in this way, but they only average over calculations of this kind. Half the time step changes the results by less than $10^{-4}$.
- **Number of random starts.** The fits use 512 random starts. With 1,024 other ones, the fits for the printed sign of the phases find the same three constants within 0.1%. If only the constants and the differences are adjusted, the factor of the differences stays at 0.80 in the first and at 0.69 in the second measurement. With all seven inputs it changes from 0.43 to 0.41 in the first and stays at 0.47 in the second. The fitted fluctuations are less certain. Those of the field change from 12.5 to 11.2% in the first measurement, and those of the couplings from 2.7% to zero in the first and from 4.9 to 1.3% in the second.
- **Rounding of the printed inputs.** `code/src/explicit_oscillator.py --rounding 2` changes every printed input of two groups by half of its last digit (`data/rounding.csv`). The detuning matters most. With 0.45 or 0.55 instead of 0.5 kHz the mean spin changes by up to 0.40 from $-x$, 0.15 from $-y$, 0.30 from $+x$ and 0.75 from $+y$ at single times, and the total spin by up to 0.28, 0.10, 0.26 and 0.62. A field of 85 or 95 Hz changes the mean spin by up to 0.16, and a changed coupling by up to 0.11.
- **Couplings read from the image.** A reading changes with the size of the sampled window by 0.0036 kHz in the median and by at most 0.0182 kHz. An error of the color bar itself is not included. The means of the groups differ from the printed ones by at most 0.008 kHz and the standard deviations by at most 0.007 kHz (`supplementary/panels.md`).
- **Tables of the earlier version.** The programs were rewritten for this folder. They reproduce the tables of the earlier version byte by byte, except for the run times in `data/fock.csv`.

## Size of the approximations

The first table compares the approximate treatment of the vibration with the exact calculation, for the printed inputs and all 17 times. The total spin with equal couplings is constant in both.

| Model | Start | Largest change of the mean spin | Largest change of the total spin | First change above 0.01 at |
|---|---|---:|---:|---:|
| Equal couplings | $-x$ | 0.091 | 0 | 2 ms |
| Equal couplings | $-y$ | 0.017 | 0 | 4 ms |
| Two groups | $-x$ | 0.021 | 0.039 | 3 ms |
| Two groups | $-y$ | 0.025 | 0.023 | 3.5 ms |
| Three groups | $-x$ | 0.026 | 0.014 | 3 ms |
| Three groups | $-y$ | 0.018 | 0.016 | 3.75 ms |

The second table tests the method for individual couplings. Every ion has its own site, but the couplings and phases are those of two or three groups, for which the exact solution is known.

| Couplings and phases | Start | Largest change of the mean spin | Largest change of the total spin |
|---|---|---:|---:|
| Two groups | $-x$ | 0.034 | 0.030 |
| Two groups | $-y$ | 0.036 | 0.028 |
| Three groups | $-x$ | 0.028 | 0.013 |
| Three groups | $-y$ | 0.024 | 0.023 |

The deviations from the experiment are several times larger. For sixty different couplings the error of the method can be larger than in this test.

## Inputs of the published curves

`code/src/explicit_oscillator.py --fit` varies the couplings, the field and the phase until the exact calculation follows the published curves for one or two groups. It starts from the printed values without phases. For three groups the names of the released files contain the couplings 0.257, 0.139 and 0.073 kHz, the phases $-0.153$, $-0.268$ and $-0.609$ rad and the field $B=0.17$. This is twice 0.085 kHz, as in the form of the Hamiltonian with total spins. Only differences of the phases matter. Minus their mean, the phases are 0.190, 0.075 and $-0.266$ rad and agree with the printed ones within 0.002 rad.

| Groups | Couplings (kHz) | Phases that follow the curves | Field (Hz) | Largest distance from the curves |
|---:|---|---|---:|---:|
| 1 | 0.1618 | | 85.0 | 0.0011 |
| 2 | 0.2345, 0.0886 | $-0.0553\pi$, $+0.0553\pi$ | 85.0 | 0.0011 |
| 3 | 0.257, 0.139, 0.073 | 0.153, 0.268, 0.609 rad | 85 | 0.0102 |

With the printed inputs the largest distance is 0.26 (two groups from $-y$).

**Why the phases appear with the opposite sign.** The curves in the released files start from $+x$ or $-y$. The program with which the authors plot them reverses the sign of $\langle\sigma^x\rangle$. Let $H(\delta,\varphi)$ be the Hamiltonian with detuning $\delta$ and phases $\varphi_i$. We found that the curves in the files follow from $H(-\delta,\varphi)$ with the printed phases. Two transformations relate this Hamiltonian to $H(\delta,-\varphi)$.

- Let $U$ rotate all spins by $\pi$ around $z$ and change the sign of $a$. Then $UH(\delta,\varphi)U^\dagger=-H(-\delta,\varphi)$.
- Let $K$ be the complex conjugation in the basis of $\sigma^z_i$ and of the vibrational quanta. Then $KH(\delta,\varphi)K=H(\delta,-\varphi)$.

Both relations also hold after the echo has changed the sign of the constant part of the push. Together they give

$$
e^{-iH(-\delta,\varphi)t}=UK\thinspace e^{-iH(\delta,-\varphi)t}\thinspace KU^\dagger .
$$

$KU^\dagger$ turns spins along $+x$ into spins along $-x$ and leaves spins along $-y$ and the ground state of the vibration as they are. $UK$ reverses $\langle\sigma^x\rangle$ and keeps $\langle\sigma^y\rangle$, $\langle\sigma^z\rangle$ and the total spin. The plotted curves are therefore those of $H(\delta,-\varphi)$ for spins that start along $-x$ or $-y$.

The paper describes its experiments with a negative detuning after the transformation $H\to-H^*$, which makes the detuning positive. With a rotation by $\pi$ around $z$, it turns the initial states $-x$ and $-y$ into $+x$ and $-y$, the initial states of the files. It also reverses the phases, but the files contain them with the printed sign. This could be the origin of the opposite sign. It is our interpretation, and the paper does not mention it.

**Effect on the comparison.** The table gives $\chi^2$ of the exact calculation for each change alone and for all inputs of the published curves. The opposite sign of the phases improves the agreement in all four cases, and a field of 85 Hz alone makes it worse.

| Inputs | Two groups from $-x$ | Two groups from $-y$ | Three groups from $-x$ | Three groups from $-y$ |
|---|---:|---:|---:|---:|
| Printed | 4,384 | 2,375 | 3,160 | 2,261 |
| Field of 85 Hz | 4,513 | 2,829 | 3,379 | 2,526 |
| Opposite phases | 3,571 | 1,816 | 2,540 | 1,758 |
| Published curves | 3,688 | 2,543 | 2,912 | 2,049 |

**Field.** The paper prints 0.09 kHz for the weak and 0.85 kHz for the strong field of its crystal of 200 ions. The names of the released files label these two fields 0.012 and 0.120. If the labels are proportional to the fields, the weak field is 0.085 kHz. The first measurement of the 60 ions does not support 85 Hz as the field of the experiment. A fit to its first 0.75 ms gives 90.2(6) Hz (`supplementary/panels.md`).

**Detuning.** The released files also contain curves for three groups with other detunings. $\chi^2$ is 3,343, 2,914 and 2,400 from $-x$ and 1,770, 2,040 and 3,192 from $-y$ for detunings of 0.4, 0.5 and 0.6 kHz.

## Limits

- **Inputs.** The sign of the phases is not settled, and the phases of the single ions are missing. The field and the couplings of the groups are printed with one or two digits.
- **Fluctuations.** The authors name fluctuations of the laser and microwave intensities and of the trap frequency as the main reason for the deviations. The paper does not give their size, and the calculations with the printed inputs leave them out. Some of the fits contain them as random changes with a normal distribution, which are the same for all ions and constant during one repetition. Faster changes, and changes that differ between the ions, are not included.
- **Fits.** Every fit to all times starts from two to four different sets of inputs, and we keep the best result. A better one could exist. The limits of these fits are wide, and no fitted value lies at an upper limit. For the fluctuations zero is the lower limit, and some fits choose it. The fits to the first 0.75 ms start only from the printed values. If one or two of the measured components are reversed there, every fit ends at a limit of the field (50 or 200 Hz) or of the coupling factor (0.3 or 2). The released files have no errors for the total spin. The fits use 0.02, a typical error in the plot of the paper for the first measurement.
- **Light shift and echo pulse.** The paper mentions a small light shift, which the echo cancels only for short times, and a composite echo pulse. The calculation leaves out the light shift and the duration of the pulse. The settings released for 10 ions suggest a duration of about 0.15 ms. In fits of the audit neither of them replaces the smaller differences between the couplings for both measurements (`supplementary/audit.md`).
- **Preparation and detection.** The paper gives an error below 1% for every ion. An error of 1% reduces the mean spin by at most 0.02, which is small compared with the mean deviations of about 0.1. It also reduces the total spin and therefore cannot explain that the measured total spin from $-y$ is larger than the calculated one.
- **Decoherence.** The paper estimates that the lasers bring about 1% of the ions into another state during 4 ms. The calculation leaves this and other decoherence out.
- **Individual couplings.** The bond dimension and the time step were varied for one initial state, without phases and at one time.
- **Total spin.** The released files have no errors for the crystal of 60 ions, so we call no single value of the total spin right or wrong.

## How the work was done

AI assistants (Claude) wrote the programs, ran them and wrote the text under the direction of the author. No human has checked the results independently.

The comparison began as a record of the [gaussianx](https://github.com/LionSR/gaussianx) library ([files](https://github.com/LionSR/gaussianx/tree/a097f8b82543826748cbfefbbfd6ff4d87f18d6e/benchmarks/nonuniform_dicke)). Instances of Claude that had not taken part in the work audited that record on [21 December](https://github.com/LionSR/gaussianx/pull/426#issuecomment-7926875335) and [22 December 2026](https://github.com/LionSR/gaussianx/pull/435#issuecomment-7932285452) and passed it. They compared its text with the tables and the paper and repeated equal couplings and two groups at 4 ms. They did not check the released files and did not repeat the calculations for individual couplings.

The report, the figures and the scripts in `code/figure-reproduction/` were written for this folder. New are the exact calculation for all times, all initial states and one, two and three groups, the inputs of the published curves, the individual couplings with these inputs, the test of the method for individual couplings, the comparison with the second measurement, the random trajectories with all fits, and the comparison with the single shots of 200 ions. The old audits do not cover them. Another instance of Claude that did not write them audited this version on 24 December 2026 (`supplementary/audit.md`). It proposed the wording of some of the last corrections, and we compared them with the tables and with the paper before we used them.
