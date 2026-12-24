# Sixty ions coupled unequally to one vibration: four models and one experiment

A comparison with S.-A. Guo, J. Ye et al., *Quantum simulation of a nonuniform Dicke model in a two-dimensional trapped-ion crystal*, [arXiv:2603.27627v3](https://arxiv.org/abs/2603.27627v3).

Sirui Lu. Draft 0.1.0, December 2026. The authors of the experiment were not involved.

**Summary.** In a crystal of 60 ions, lasers couple the spin of every ion to one vibration of the whole crystal. The usual model of such a system has equal couplings. Then the 60 spins act as one large spin, and the calculation is easy. In the experiment of Guo et al. the couplings differ by a factor of seven. We compare the measured spins with four models, from equal couplings to a separate coupling for every ion. In the experiment the spins tilt out of the plane in which they start and then return most of the way to this plane. With equal couplings they stay tilted. With two groups of ions the mean spin returns, because the weakly coupled half passes this plane while the other half remains partly tilted. With a separate coupling for every ion the mean spin comes only slightly closer to the experiment, and the total spin does not. Deviations of about five error bars remain on average, and of about eight in a second measurement with 60 ions. Neither the grouping of the ions nor our numerical approximations explain them. Other values of the field, the coupling strength and the detuning remove much of the deviation of the second measurement, but little of the first. Both measurements come much closer to the calculation if these inputs also fluctuate from one repetition to the next and if the couplings differ from each other by only about half of the calibrated amount. Neither change is enough alone. This is the result of a fit, and the cause of the deviations is open. An exact calculation reproduces the calculated curves of the paper. They use the unrounded field and couplings, which agree with the printed values after rounding. With the Hamiltonian as printed, the phases need the opposite sign.

## The experiment

Every ion has two internal states, which form a spin. Two laser beams push an ion if its spin points up. The push oscillates slightly faster than the crystal vibrates as a whole. All ions therefore drive the same vibration, and the vibration acts back on all spins. A microwave field rotates the spins at the same time. Many spins that share one oscillator are known as the Dicke model. It describes atoms that interact with one mode of light, and it is used to study how an isolated quantum system comes to equilibrium.

If all couplings are equal, the 60 spins act as one large spin. Its length, the total spin, cannot change, and this makes the model easy to solve. In the crystal the couplings are not equal, because the light of the lasers is not equally strong everywhere and the ions do not all take part in the vibration equally. The coupling grows from one end of the crystal to the other (Fig. 1a). The crystal is also slightly curved, so the ions feel the push at slightly different phases of its oscillation. These are the motional phases.

All spins start along $-x$ or along $-y$, and the vibration starts close to its ground state. After an evolution time of up to 4 ms the experiment measures all spins along $x$, $y$ or $z$. The results are the mean spin of the ions and the total spin. In a second measurement the spins start along $+x$ and $+y$.

The push has a part that does not depend on the spin. To cancel it, the experiment flips all spins at half of the evolution time and shifts the lasers by half a period. The constant part of the push then acts in the opposite direction, while everything else continues as before. This cancels the constant part only if the evolution is short compared with the 2 ms period of the detuning. At later times a strong effect remains, and the calculation contains it. For spins that start along $-x$ it causes the whole tilt towards $-z$, because without it a symmetry keeps $\langle\sigma^z\rangle$ at zero. The echo does not run the evolution backwards, so the spins do not return to their initial direction. Every evolution time is a separate experiment with its own echo.

The four models differ only in how they describe the unequal push (Fig. 1b). In the first, all ions have the same coupling. In the second and third, the ions are sorted by their coupling into two or three groups, and all ions of a group have the same coupling and the same phase. The last model keeps a separate coupling for every ion. The detuning of the lasers and the initial states are the same in all models. No input is fitted to the measured spins, except where we say so.

![Top: positions of the 60 ions, with colors that show a coupling growing from left to right. Bottom: the couplings in increasing order, with one, two and three steps for the models with equal couplings, two groups and three groups.](fig1.png)

**Figure 1. Couplings of the ions and what the models assume.** (a) Positions and couplings of the 60 ions, read from Fig. 7(a) of the paper. (b) The same couplings in increasing order. The models use one value for all ions, one for each of two groups of 30 ions or three groups of 20 ions, or one for every ion. Bars show how much a reading changes with the size of the window in which we sample the color.

## Results

### Equal couplings miss the return of the spins

Figure 2 shows the mean spin of the ions. During the first half millisecond all models agree within 0.03, so these points do not tell them apart. Later the model with equal couplings fails. In the experiment the spins first tilt towards $-z$ and then return most of the way. In this model they are still strongly tilted at the end.

The total spin shows that no other value of the common coupling can repair the model (Fig. 3, top). Equal couplings conserve the total spin. In the experiment it falls to about 0.6 of its largest value.

![Six panels with the three components of the mean spin against time, for spins that start along minus x and minus y. Points show the experiment, lines the models.](fig2.png)

**Figure 2. Mean spin of the 60 ions.** Circles: experiment, with standard errors that are mostly smaller than the symbols. Lines: models with equal couplings, two groups and three groups, for the inputs printed in the paper. Band: range of three calculations with individual couplings, which make different assumptions about the unpublished phases of the single ions (Methods). One of them also uses the field of the published curves. Dotted line: published curve for three groups.

### In two groups the spins drift apart

With two groups of different coupling the mean spin returns (Fig. 2, bottom). Compared with equal couplings, the mean deviation of its $z$ component falls to a quarter for one initial state and to a fifth for the other. The lower panels of Fig. 3 show how this happens in the model with the printed inputs. Both halves of the ions first tilt towards $-z$, and they return by similar amounts until about 2.75 ms. Then the weakly coupled half continues and passes zero between 3 and 3.5 ms, while the strongly coupled half remains partly tilted. At 4 ms the mean of both is close to zero although neither half is there. Each half still acts as one large spin of constant length. The total spin falls because these two large spins no longer point in the same direction. At 4 ms their mean directions enclose an angle of 65 degrees if the ions start along $-x$ and of 136 degrees if they start along $-y$.

This picture comes from the model. The released values for the 60 ions are averages over all ions. The experiment detects every ion, and the same measurement evaluated separately for the two halves would test the picture directly. For the second crystal of the paper, with 200 ions, the released single shots resolve every ion and allow this test.

Two groups improve mainly the $z$ component. For spins that start along $-x$, the deviations of the other two components even grow (Table 1). The same is true for the curves published with the experiment.

![Top: total spin against time, which stays at one for equal couplings and falls in the experiment and in the other models. Bottom: z component of the strongly and the weakly coupled half in the model with two groups.](fig3.png)

**Figure 3. Total spin and the two halves of the ions.** Top: total spin divided by its largest value. The released files have no error bars for it. In the plot of the paper they are 0.015 to 0.03 after 1 ms. Lines and band as in Fig. 2. Bottom: $\langle\sigma^z\rangle$ of the strongly and the weakly coupled half in the model with two groups, for the printed inputs and without an approximation. Circles are the measured mean of all ions.

### More detail does not remove the remaining deviations

On average over both initial states, the mean spin deviates from the experiment by six error bars with two groups and by five with a separate coupling for every ion. The total spin does not come closer. Two deviations appear in every model with unequal couplings.

First, some components turn earlier in the experiment. Three of the six measured curves in Fig. 2 pass zero between 1 and 2 ms, $\sigma^x$ and $\sigma^y$ for spins that start along $-x$ and $\sigma^y$ for spins that start along $-y$. The calculated curves do so 0.2 to 0.4 ms later for spins that start along $-x$ and 0.4 to 0.7 ms later for those that start along $-y$.

Second, for spins that start along $-y$ the calculated total spin becomes much too small after 3 ms. It ends at about half of the measured value.

For spins that start along $-x$, two groups lie 0.1 to 0.2 above the measured total spin between 3 and 3.75 ms and come close to it only at the last time. Three groups and individual couplings end clearly below the experiment.

The grouping of the ions is not the reason for these deviations, because individual couplings give the same picture. Our approximate treatment of the vibration is not the reason either. For groups of ions we also solved the model exactly, and with unequal couplings no value changes by more than 0.04. The calculation with one site for every ion passes the same test. The inputs, however, are printed with one or two digits only. If the detuning changes by half of its last digit, 0.05 kHz, the mean spin calculated for two groups changes by up to 0.4 at single times, as much as the deviations discussed here.

**Table 1. Mean absolute deviation from the experiment** over the 17 evolution times, for spins that start along $-x$ or $-y$. The error bar is the median of the measurement. $\chi^2$ is the sum of the squared deviations in units of the error bars over the 51 values of the mean spin. The columns with † have the inputs of the published curves, the others the printed ones. Three groups † is an exact calculation, and the other groups use the approximate treatment of the vibration. The individual couplings are combined with the mean phases of three groups.

| Start | Quantity | Error bar | Equal couplings | Two groups | Three groups | Individual couplings | Three groups † | Individual couplings † |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| $-x$ | $\langle\sigma^x\rangle$ | 0.024 | 0.108 | 0.195 | 0.144 | 0.117 | 0.156 | 0.118 |
| $-x$ | $\langle\sigma^y\rangle$ | 0.026 | 0.147 | 0.184 | 0.150 | 0.136 | 0.154 | 0.140 |
| $-x$ | $\langle\sigma^z\rangle$ | 0.018 | 0.366 | 0.093 | 0.087 | 0.109 | 0.060 | 0.079 |
| $-x$ | Total spin | not released | 0.242 | 0.096 | 0.084 | 0.111 | 0.066 | 0.100 |
| $-x$ | $\chi^2$ | | 7068 | 4296 | 3189 | 2904 | 2912 | 2445 |
| $-y$ | $\langle\sigma^x\rangle$ | 0.020 | 0.218 | 0.143 | 0.164 | 0.159 | 0.148 | 0.145 |
| $-y$ | $\langle\sigma^y\rangle$ | 0.022 | 0.140 | 0.138 | 0.113 | 0.081 | 0.117 | 0.091 |
| $-y$ | $\langle\sigma^z\rangle$ | 0.019 | 0.225 | 0.043 | 0.057 | 0.057 | 0.044 | 0.046 |
| $-y$ | Total spin | not released | 0.232 | 0.124 | 0.130 | 0.137 | 0.080 | 0.093 |
| $-y$ | $\chi^2$ | | 6118 | 2353 | 2272 | 1844 | 2049 | 1760 |

### Adjusted inputs explain only a part of the deviations

The authors measured 60 ions a second time, with spins that start along $+x$ and $+y$. The paper shows these data as distributions of the collective spin, averaged over time, and without a calculation, because two or three groups would deviate too much from them. It gives the same field as before and no detuning. We assume that the detuning and the calibrated couplings of the first measurement also hold here. On average over both initial states, the mean spin deviates in the same order of the four models as before, but by more (Table 2). The total spin falls less than in the first measurement, so equal couplings are now the closest model for it. With individual couplings about eight error bars remain, and for spins that start along $+x$ the calculated total spin falls much too fast (Fig. 4).

A part of this has a simple reason. During the first half millisecond, spins that start along $y$ turn around $x$ almost only because of the field. In the second measurement they turn faster by about a tenth, so the field was stronger than printed. The detuning may have changed as well, and spins that start along $+y$ react strongly to it. With two groups, half of its last printed digit changes their calculated mean spin by up to 0.75.

We therefore adjusted inputs of the model with individual couplings to each measurement. The first step changes only three constants, the field, one common factor for all couplings and the detuning. The deviation of the second measurement then falls to the size of the first, which itself hardly improves. About five error bars remain in both. Other constants can thus explain why the second measurement deviates more, but not what both measurements have in common.

The authors attribute the deviations mainly to parameters that change from one repetition to the next, such as the intensities of the lasers and of the microwave and the trap frequency. In the second step we therefore let the field, the strength of the couplings and the detuning fluctuate. The mean spin comes closer, but after 3 ms the total spin remains too small by 0.2 to 0.3 for spins that start along $-x$ or $+x$. The total spin falls because strongly and weakly coupled ions turn apart, and fluctuations that all ions share do little against this.

In our fits both quantities come close to the experiment only if the couplings may also differ less from each other. The fits then choose 43 to 62% of the calibrated differences, for both measurements and for all three assumptions about the phases. Even then most values lie outside their error bars. These fits adjust seven inputs, so they do not show that the calibration is wrong, and we know no reason for smaller differences. But they lead to a test. In the fits, the strongly and the weakly coupled half enclose at 4 ms on average only about half of the angle that follows from the calibrated couplings. The evaluation by halves proposed above would show this. A new calibration of the single couplings during the measurement would also decide.

![Eight panels with the three components of the mean spin and the total spin for spins that start along plus x and plus y. The calculation with the printed inputs misses the points, three adjusted inputs bring the mean spin closer, and seven also the total spin.](fig4.png)

**Figure 4. The second measurement.** Circles: experiment. Band: range of the three calculations with individual couplings, as in Fig. 2. Dashed: field, strength of the couplings and detuning adjusted to these data. Dotted: also their fluctuations and the differences between the couplings adjusted. Both fits use the printed mean phases of three groups. Top row: start along $+x$. Bottom row: start along $+y$.

**Table 2. Both measurements and adjusted inputs.** Mean deviation from the experiment, averaged over both initial states of each measurement. For the mean spin it is given in error bars, and the total spin is divided by its largest value. The second column counts the inputs that are fitted to the same data. Constants are the field, one factor for all couplings and the detuning. Fluctuations are the changes of these three from one repetition to the next. Differences are those of the couplings from their mean, multiplied by one factor. All rows with individual couplings use the printed mean phases of three groups.

| Model | Adjusted inputs | First measurement, mean spin | First measurement, total spin | Second measurement, mean spin | Second measurement, total spin |
|---|---:|---:|---:|---:|---:|
| Equal couplings | 0 | 9.3 | 0.24 | 12.8 | 0.12 |
| Two groups | 0 | 6.1 | 0.11 | 9.1 | 0.16 |
| Three groups | 0 | 5.5 | 0.11 | 8.3 | 0.20 |
| Individual couplings | 0 | 5.0 | 0.12 | 8.2 | 0.20 |
| Individual couplings, adjusted: constants | 3 | 5.0 | 0.10 | 4.7 | 0.13 |
| Individual couplings, adjusted: constants and fluctuations | 6 | 4.0 | 0.08 | 4.2 | 0.12 |
| Individual couplings, adjusted: constants and differences | 4 | 5.3 | 0.08 | 5.2 | 0.06 |
| Individual couplings, adjusted: all of these | 7 | 2.3 | 0.05 | 3.3 | 0.04 |

### The published curves use unrounded inputs and phases of the opposite sign

The paper contains calculated curves for one, two and three groups. With the printed inputs our curves differ from them by up to 0.26 at single times, although both belong to the same model. An exact calculation finds the reason (Fig. 5). It reproduces all published curves within about 0.01 after three changes. The microwave field is 85 Hz, which the paper rounds to 0.09 kHz. The couplings are not rounded either. All motional phases have the opposite sign.

For one and two groups we found these values by a fit to the published curves. For three groups the released files are named after their inputs, and there the phases have the printed sign. The curves in these files follow from the printed phases only if the detuning has the opposite sign. The program with which the authors plot the curves then reverses the $x$ component. Both steps together are equivalent to the printed detuning with opposite phases (`supplementary/checks.md`). The paper uses a similar transformation for its experiments with a negative detuning. It also reverses the phases, and this could be the origin of the opposite sign.

Which sign describes the crystal is open. The calibration described in the paper measures the cosine of phase differences, and the cosine is the same for both signs. The measured spins are closer to the calculation with the opposite sign. If only the sign changes, $\chi^2$ falls by about a fifth for both initial states and for two and three groups. The two deviations of the first measurement described above remain with either sign.

![Eight panels with the three components of the mean spin and the total spin for three groups. The published curves lie on the dotted lines and not on the solid ones.](fig5.png)

**Figure 5. The published curves for three groups and their inputs.** Squares: published curves. Solid lines: exact calculation with the printed inputs. Dotted lines: exact calculation with a field of 85 Hz, unrounded couplings and phases of the opposite sign. Circles: experiment. Top row: start along $-x$. Bottom row: start along $-y$. The paper has no calculated total spin.

## Methods

**Model.** The Hamiltonian of the paper is

$$
H=\sum_{i=1}^{N}\frac{g_i}{\sqrt N}\thinspace(1+\sigma^z_i)\left(a\thinspace e^{i\varphi_i}+a^\dagger e^{-i\varphi_i}\right)-\delta\thinspace a^\dagger a+B\sum_{i=1}^{N}\sigma^x_i
$$

with $N=60$ ions. The operator $a$ removes one quantum of the common vibration, $g_i$ is the coupling and $\varphi_i$ the motional phase of ion $i$, $\delta$ is the detuning of the push above the frequency of the vibration, and $B$ is the microwave field. We set $\hbar=1$ and quote $g$, $\delta$ and $B$ divided by $2\pi$. The calculation starts with all spins along $-x$ or $-y$ and the vibration in its ground state.

**Echo.** At half of the evolution time, a pulse rotates all spins by $\pi$ around $x$, and the lasers are shifted by half a period. In a frame that follows the pulse, only the 1 in $(1+\sigma^z_i)$ changes its sign. The calculation changes this sign and treats the pulse as instantaneous.

**Quantities.** The mean spin is the average of $\langle\sigma^x_i\rangle$, $\langle\sigma^y_i\rangle$ and $\langle\sigma^z_i\rangle$ over all ions. The total spin is $\langle S^2\rangle$ with $\mathbf S=\frac12\sum_i\boldsymbol\sigma_i$, divided by its largest value $30\cdot31=930$.

**Table 3. Inputs.** The paper does not say by how much the parameters fluctuate. The calculations leave this out, except for some of the fits in Table 2.

| Input | Value | Origin |
|---|---|---|
| Detuning $\delta$ | 0.5 kHz | printed for the first measurement, assumed for the second |
| Microwave field $B$ | 90 Hz | printed. The published curves have 85 Hz. |
| Couplings, equal | 0.16 kHz | printed |
| Couplings, two groups | 0.23 and 0.09 kHz | printed means of the calibrated values |
| Couplings, three groups | 0.26, 0.14 and 0.07 kHz | printed means of the calibrated values |
| Phases, two groups | $0.056\pi$ and $-0.056\pi$ | printed. The published curves have the opposite sign. |
| Phases, three groups | $0.061\pi$, $0.024\pi$ and $-0.085\pi$ | printed. The published curves have the opposite sign. |
| Couplings of the single ions | 0.05 to 0.35 kHz | read from the colors of Fig. 7(a) of the paper |
| Phases of the single ions | not published | assumed |

**Groups of ions.** The ions of a group have the same coupling and phase, so their spins add up to one large spin. For every set of projections of the large spins on $z$, the vibration is in a displaced and squeezed state, with the same squeezing for all of them. The time-dependent variational principle gives the evolution of these states (`gaussianx.tn.ClusteredDicke`). This form is exact without the microwave field and an approximation with it.

**Groups without the approximation.** `code/src/explicit_oscillator.py` stores the amplitudes of 256 levels of the vibration for every set of projections. It alternates between rotations of the spins by the microwave field and exact displacements of the vibration. The remaining errors come from the time step and are below $10^{-4}$. In this text we call this calculation exact.

**Individual couplings.** Sixty different couplings need the full space of 60 spins, so an exact solution is not possible. We use a matrix product state with one site for every ion and a bond dimension of 4. The displacement of the vibration depends on the spins through one weighted sum (`gaussianx.tn.SiteDicke`). Three calculations test the unknown phases. The first has no phases. The second gives every ion the printed mean phase of its group in the division into three groups. The third has the opposite sign of these phases and a field of 85 Hz, as in the published curves.

**Adjusted inputs.** A fit needs many calculations, so we use a faster method with random classical trajectories, known as the truncated Wigner method (`code/src/truncated_wigner.py`). Every spin starts as a vector whose component along the initial direction is $\pm1$, and the two others are $+1$ or $-1$ at random. The vibration starts with a random amplitude that has the spread of the ground state. All of them follow the classical equations of motion, and the average over many starts gives the mean spin and the total spin. The fluctuations are random numbers with a normal distribution, the same for all ions. The fit minimizes the squared deviations of the mean spin in units of the error bars, plus those of the total spin in units of 0.02, a typical error in the plot of the paper.

**Measured and published values.** We use the [files that the authors released](https://doi.org/10.6084/m9.figshare.31307455.v6) (version 6). They contain the mean spin at 17 times with standard errors from 200 repetitions, the second moments that give the total spin, and the calculated curves. The couplings of the single ions are not in these files. We read them from the image in the paper. A reading changes by 0.004 kHz in the median, and by at most 0.018 kHz, with the size of the sampled window. The means of the groups agree with the printed ones within 0.01 kHz.

## Checks

- **Published deviations.** The released curves and error bars give the six values of $\chi^2$ that the paper prints.
- **Treatment of the vibration.** The approximation changes the mean spin by at most 0.03 and the total spin by at most 0.04 for two and three groups. For equal couplings it changes the mean spin by up to 0.09. The largest change of a $\chi^2$ is 2%.
- **Two exact programs.** For two groups and one evolution time, an independent program with sparse matrices gives the same values to five digits.
- **One site for every ion.** With the couplings and phases of two and three groups, this method agrees with the exact calculation within 0.04 at all times.
- **Time step.** With half the time step, the approximate calculations for one and two groups change by less than 0.001.
- **Trajectories.** The random trajectories agree within about 0.03 with the matrix product states for individual couplings, for the printed inputs and for adjusted inputs without fluctuations. For equal couplings they agree within about 0.01 with the exact solution. The largest of these differences is somewhat larger than one error bar.
- **Bond dimension.** For individual couplings without phases and spins that start along $-y$, doubling the bond dimension changes the total spin at 4 ms by 0.006, and a smaller time step changes it by less than 0.001. These two tests cover one time.

All checks with their numbers are in `supplementary/checks.md`, and `supplementary/panels.md` goes through the figures of the paper one by one.

## Limits

- **Inputs.** The sign of the motional phases is not settled, and the phases of the single ions are missing. Most inputs are known to one or two digits only. The paper does not say whether the detuning and the calibration of the couplings also belong to the second measurement.
- **Model.** The calculation contains only the vibration of the whole crystal. Other vibrations, a small light shift that the echo cancels only for short times, the duration of the echo pulse, errors of the preparation and the detection, and decoherence are left out.
- **Fits.** The fits test only the reasons that they contain. Another reason with a similar effect could take the place of the smaller differences between the couplings. In a test of the audit, a constant light shift of about 0.05 kHz did so in part for the second measurement, but not for the first (`supplementary/audit.md`).
- **Individual couplings.** For sixty different couplings there is no exact solution to compare with. The tests above use at most three different couplings, or a single evolution time.
- **Second crystal.** The paper also measures a crystal of 200 ions with a negative detuning. The calculation with individual couplings describes it only in part. For one of its two initial states the paper and the name of the released file give $+y$, but the released single shots speak for $-y$, and the calculation from $-y$ follows the measured $y$ and $z$ components. The components that stay small in the experiment become up to three times as large for both initial states, and we do not know the reason (`supplementary/panels.md`).
- **Total spin.** The released files have no error bars for the total spin of the 60 ions, so we give deviations but no verdicts for single points.
- **Not compared.** The running averages in Figs. 1(e, f) contain the same data as Figs. 1(c, d) and are not a separate test. The distributions of the collective spin (Fig. 2) and the entropies of small groups of ions (Figs. 3 and 4) are not part of this comparison. Of the data behind Figs. 2(i, j) we use the mean spin and the total spin.
