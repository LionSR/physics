# Pair correlations after a light pulse: a quantum computer and three calculations without noise

A comparison with E. Granet et al., *Superconducting pairing correlations on a trapped-ion quantum computer*, [arXiv:2511.02125v3](https://arxiv.org/abs/2511.02125v3). It covers the experiment with a light pulse.

Sirui Lu. Draft 0.1.0, December 2026. The authors of the experiment were not involved.

**Summary.** A light pulse can create pairs of electrons in an insulator and set up a phase relation between them. Granet et al. follow this process on a quantum computer with 36 lattice sites and report a significant increase of the correlations between the pairs. We calculate the same circuit without noise on 16 sites, and also with the light switched off and with shorter time steps. The calculation with light agrees with the data after their correction for noise. In the calculation, however, more than half of the increase also occurs without light, so the increase alone does not show an effect of the light. Directly after the pulse, the signal is this large mostly because the two time steps of the pulse are long. Three other observations do show the light: the high density of pairs, the correlation between diagonal neighbours, and the difference between the directions along and across the field. The signs of the correlations are the reverse of those in η pairing, the kind of superconductivity to which the paper assigns them.

## The experiment

In the Hubbard model, electrons hop between neighbouring sites of a lattice, and two electrons on the same site repel each other. With one electron per site and a strong repulsion, the electrons cannot move freely, and the system is an insulator. Only few sites hold a pair of electrons, which is called a doublon. A doublon forms when an electron hops onto an occupied neighbouring site and leaves an empty site behind.

A light pulse acts on the electrons through its electric field, which gives every hop a complex phase. The pulse supplies energy, so that more doublons form, and it changes the phase relation between pairs on different sites. In calculations for a chain, [Kaneko et al.](https://doi.org/10.1103/PhysRevLett.122.077002) found that light can produce η pairing in this way. In this kind of superconductivity, [proposed by Yang](https://doi.org/10.1103/PhysRevLett.63.2144), the pairs occupy one common state whose sign alternates from site to site.

The experiment measures the pair correlation $P(x,y)$. It is the amplitude for removing a pair from one site and adding it at another site, $x$ and $y$ lattice spacings away, without any other change of the state. It vanishes if the pairs on the two sites have no definite phase relation. The paper adds up $P$ over all distances with alternating signs, such that nearest neighbours count as positive. We call the result the staggered sum.

The quantum computer, which we call the device, represents a periodic lattice of 6 × 6 sites. It applies hopping and repulsion in turn, each for a short time step, and approaches the true evolution as the steps become shorter. Every gate adds noise, which limits the number of steps. The experiment divides the pulse into two steps and adds up to two further steps without a field. Every circuit is repeated 225 to 400 times. The averages are the raw values. For some quantities the authors also give mitigated values, which they extrapolate to zero detected errors.

The paper describes the correlations as η pairing and draws four conclusions about the pulse. First, the pair correlations increase significantly and are then especially strong between nearest neighbours. Second, the staggered sum decreases in the further steps but stays significantly above its initial value, while its weight moves from nearest neighbours to larger distances. Third, when the field points along one axis, the correlation increases only in this direction, from which the paper infers that the increase is not just due to the evolution in time but requires the light. Fourth, the results are evidence that the effect known from chains can carry over to larger lattices, and it may even be robust to finite time steps.

To test these conclusions, one has to know what the circuit does without noise and what it does without light. The paper gives neither of them for the state of the device after the pulse. A calculation provides both. The paper does give a few values without noise, for a smaller lattice and for the state before the pulse. They test this calculation (see Checks).

## Results

### The exact circuit agrees with the mitigated values

Figure 1 compares the data with three calculations. They use 16 sites, because the state of 36 sites is far too large to store. The *exact circuit* contains the gates of the experiment without noise. The other two calculations change one element each. The *circuit without light* has the same steps with the field switched off. The *pulse in 12 steps* divides the same pulse into shorter time steps.

The raw values of the staggered sum lie below the exact circuit at all four times (Fig. 1a, Table 1). This is expected, because noise weakens correlations. The mitigated values agree with the exact circuit at seven of the eight points in Fig. 1a and b. For the staggered sum this is a weak test, because the circuit without light differs from the mitigated values by no more than about two of their large error bars. The doublon density is a strong test. After the pulse, its mitigated value coincides with the exact circuit and lies far above the circuit without light.

![Four panels with averages against time. Circles show the device, squares the exact circuit, triangles the circuit without light and diamonds the pulse in 12 steps.](fig1.png)

**Figure 1. Pair correlation during and after the pulse,** per site. (a) Staggered sum. (b) Doublon density, the fraction of sites with a doublon. The dotted line is its value in a completely random state. (c, d) Parts of the staggered sum from nearest neighbours and from sites at distance two, counted in bonds. Filled circles: raw values of the device with standard errors. Open circles: mitigated values, shifted to the right for clarity. Squares and triangles: exact circuit and circuit without light after every step. The lines between them guide the eye. Diamonds and dash-dotted line: pulse in 12 steps. All calculations start from the same prepared state of 16 sites. The pulse acts during the shaded time, and $t$ is the hopping amplitude.

**Table 1. Staggered sum per site** at the four measured times, in units of $1/t$. A number in parentheses is the standard error of the last two digits.

| Time | Device, raw | Device, mitigated | Exact circuit | Circuit without light | Pulse in 12 steps |
|---:|---:|---:|---:|---:|---:|
| 0 | 0.0500(48) | 0.0732(93) | 0.074 | 0.074 | 0.074 |
| 0.75 | 0.266(25) | 0.424(86) | 0.384 | 0.250 | 0.137 |
| 1.125 | 0.115(39) | 0.18(14) | 0.305 | 0.268 | 0.268 |
| 1.5 | 0.132(43) | 0.54(20) | 0.282 | 0.236 | 0.224 |

### In the calculation, more than half of the increase does not need the light

The paper compares the state after the pulse with the state before it. This comparison does not isolate the effect of the light, because the time steps also change the state when the light is off. In the calculation without light, the staggered sum rises to two thirds of its value with light. The part from nearest neighbours, which the paper emphasizes, becomes even larger without light than with it (Fig. 1c).

Directly after the pulse, the signal is this large mainly because the time steps are long. During one step, the repulsion turns the phase of a doublon by three radians, almost half a turn. Hopping and repulsion then do not blend into a continuous evolution. They act like a few strong kicks, which create doublons even without a field. With short steps most of the increase without light disappears, and the increase with light shrinks as well (Fig. 3). A small part remains without light, because the prepared state is not exactly the ground state and changes even without a field. Directly after the pulse, this part is still more than half of the increase with light.

The device did not run the circuit without light. Such a run needs the same gates with other angles, and it would separate the two effects in the experiment itself.

### Three observations need the light

Three observations on the device do not fit the circuit without light, even if random errors are added to it.

- **Doublon density.** A completely random state has a density of one quarter. Errors that randomize the state can bring the density up to this value but not beyond it. Directly after the pulse, the raw density lies above it, as the paper notes, whereas without light it stays far below.
- **Diagonal neighbours.** Directly after the pulse, the pair correlation between diagonal neighbours is negative (Fig. 2a). Without light it is weak at this time. Random errors weaken correlations, so they cannot explain the measured strength.
- **Direction of the field.** When the field points along $x$, the correlation between nearest neighbours is large along the field and vanishes across it (Fig. 2b). When the field points along the diagonal, the device shows no difference between the two directions (Fig. 2a), and without light they are equivalent in the calculation.

The third observation shows most directly that the field acts on the pairs. It does not show that the increase needs the light, because without a field the calculated correlation grows in both directions. The field strengthens it along its own direction and suppresses it across.

The steps after the pulse show the light as well. One step later, the part from nearest neighbours is zero within the error on the device and small in the exact circuit (Fig. 1c), while the part from distance two remains (Fig. 1d). Without light, nearest neighbours dominate at all times. Noise that weakens all parts by a similar factor cannot turn the second pattern into the first.

![Two panels with the pair correlation for single displacements after the pulse, for the device and the three calculations. A row of signs shows the signs in η pairing, which are the reverse for nearest and diagonal neighbours.](fig2.png)

**Figure 2. Pair correlation for single displacements directly after the pulse.** (a) Field along the diagonal, as in Fig. 1. The row at the bottom gives the signs that η pairing would have. (b) Field along $x$. Circles: raw values of the device. Squares, triangles and diamonds: exact circuit, circuit without light and pulse in 12 steps. Their error bars, mostly smaller than the symbols, connect the results of two different lattices of 16 sites.

### The signs are the reverse of those in η pairing

In η pairing, the pair correlation is negative between nearest neighbours and positive between diagonal neighbours. The measured and the calculated signs are the reverse (Fig. 2a). The positive sign between nearest neighbours already exists in the insulator before the pulse. There, a doublon and an empty site come from a single hop between two neighbours, and the doublon sits on either of the two sites with the same amplitude.

The staggered sum expresses this in one number. It equals $2(d-e)$, where $d$ is the doublon density and $e$ is the strength of η pairing (see Methods). Pairs without any phase relation have $e=d$, and their staggered sum vanishes. A positive sum therefore means less η pairing than in a collection of unrelated pairs. The pulse does increase $e$ in the calculation, which only a field can do in a continuous evolution. But it increases $d$ by more, and this is what the staggered sum shows.

### The size of the signal depends on the time steps

Figure 3 shows the end of the pulse when the same pulse is divided into more and shorter steps. From two to 24 steps the staggered sum falls to about a third. With three steps it is even smaller with light than without. Its size at this time is therefore a property of the circuit and not of the light pulse that the circuit approximates. The doublon density, the part from distance two and the strength of η pairing are larger with light than without for every number of steps. These effects of the light are robust, although their size also depends on the steps.

At the two later times the number of steps matters less. With 24 steps the staggered sum keeps about four fifths of its value or more, and most of its increase then needs the light. This supports the paper. Short steps change the picture of this time in another way, however. The paper describes it as a relaxation, whereas in 12 steps the averages oscillate (Fig. 1).

![Three panels with averages at the end of the pulse against the number of time steps, with the light on and off.](fig3.png)

**Figure 3. End of the pulse against the number of time steps,** per site. (a) Staggered sum. (b) Doublon density. (c) Part from distance two. Squares: with light. Triangles: without light. The diamond is the pulse in 12 steps of Fig. 1. The device ran two steps, and its symbols are shifted to the left for clarity.

### Four kinds of errors

Table 2 separates four errors directly after the pulse.

**Table 2. Errors directly after the pulse,** per site. Statistics: standard error of the measurement. Lattice: difference between two lattices of 16 sites with different shapes, and change from 16 to 20 sites. Time steps: exact circuit minus the same pulse in 24 steps. Noise: raw value minus exact circuit, with the statistical error. This difference also contains the effect of the lattice.

| Quantity | Statistics, raw | Statistics, mitigated | Lattice, two shapes | Lattice, 20 sites | Time steps | Noise |
|---|---:|---:|---:|---:|---:|---:|
| Staggered sum | 0.025 | 0.086 | 0.0004 | 0.0007 | 0.248 | −0.118(25) |
| Doublon density | 0.0024 | 0.0081 | 0.0001 | 0.0002 | 0.101 | −0.0128(24) |
| Part from nearest neighbours | 0.012 | not published | 0.0009 | 0.0016 | 0.098 | 0.000(12) |
| Part from distance two | 0.018 | not published | 0.0021 | 0.0017 | 0.114 | −0.080(18) |

- **Statistics.** The mitigation more than triples the statistical errors.
- **Lattice.** The estimated effect of the lattice size is much smaller than the statistical errors. At later times it grows, and for the part from distance two it almost reaches the error bar of the raw values.
- **Noise.** The raw values deviate from the exact circuit by up to about five standard errors. A single number does not describe this noise. If it moved every quantity by the same fraction towards the random state, the doublon density would fix this fraction. After the pulse the staggered sum would then come out right, but the part from nearest neighbours too small. We therefore do not count the agreement of the sum as a success.
- **Time steps.** Directly after the pulse, the two long steps cause the largest error. At the two later times the effect of the noise on the staggered sum is larger. The error of the time steps does not enter the comparison between the device and the exact circuit, because both contain the same steps. It limits what both of them say about a light pulse.

### Which part of the published signal needs the light

The light acts on the pairs, but the increase of the staggered sum directly after the pulse is not the observation that shows it. Table 3 goes through the conclusions of the paper.

**Table 3. Conclusions of the paper about the pulse, and the result of this comparison.** Numbers in parentheses are standard errors of the last two digits.

| Published conclusion | Result |
|---|---|
| The pulse increases the pair correlations significantly. | The increase is clear in the raw data. In the calculation more than half of it also occurs without light. |
| After the pulse the correlations are especially strong between nearest neighbours. | On the device they are equally strong along one diagonal. The part from nearest neighbours does not need the light. |
| After the pulse the staggered sum stays significantly above its initial value. | True in the calculation, with and without light. In the raw data the excess is 1.7 and 1.9 standard errors at the two times, and 2.5 for both together. |
| After the pulse the part from nearest neighbours decreases, and the part from larger distances increases. | The decrease is clear on the device. In the calculation a decrease of this size needs the light, and in 12 steps this part oscillates instead (Fig. 1c). The part from all larger distances grows a little in the exact circuit and in the circuit without light. On the device it does not change within its error. It is 0.117(25), 0.123(39) and 0.134(40) at the three times. |
| A field along one axis increases the correlation only in this direction, so the increase is not just due to the evolution in time. | The difference between the directions requires the light. Without light the correlation would increase in both directions. |
| The correlations are of the η type. | The signs are the reverse. The strength of η pairing increases, but less than the doublon density. |
| The effect can carry over to larger lattices and may be robust to finite time steps. | Supported in part. In the calculation the light raises the strength of η pairing for every number of steps. The staggered sum directly after the pulse depends strongly on this number. |

## Methods

**Model.** The Hamiltonian is

$$
H(s)=-t\sum_{\langle ij\rangle\sigma}\left(e^{iA(s)}c_{i\sigma}^\dagger c_{j\sigma}+\mathrm{h.c.}\right)+U\sum_i n_{i\uparrow}n_{i\downarrow}
$$

on a square lattice with one electron per site and $U=8t$. The site $i$ lies to the right of $j$ or above it. The vector potential of the pulse is $A(s)=\frac{\pi}{2}(1-\cos\omega s)$ with $\omega=4\pi t/3$. The pulse lasts half a period of the light, until $s=\pi/\omega=0.75/t$. For the field along $x$, only the bonds along $x$ have the phase $A(s)$. We set $\hbar=1$ and use $1/t$ as the unit of time.

**Quantities.** With $\Delta_i^\dagger=c_{i\uparrow}^\dagger c_{i\downarrow}^\dagger$ and $N$ sites, the pair correlation (Eq. 6 of the paper) is

$$
P(x,y)=\frac{1}{N}\sum_i\left\langle\Delta_i^\dagger\Delta_{i+(x,y)}+\mathrm{h.c.}\right\rangle .
$$

The staggered sum is $-\sum(-1)^{x+y}P(x,y)$ over all $(x,y)\neq(0,0)$. The strength of η pairing is $e=\langle\eta^\dagger\eta\rangle/N$ with $\eta=\sum_i(-1)^{x_i+y_i}c_{i\downarrow}c_{i\uparrow}$. The definitions give $2(d-e)$ for the staggered sum, where $d$ is the doublon density.

**Exact circuit.** We apply the gates of the authors' [released program](https://doi.org/10.5281/zenodo.17483197) to the exact state, with the library [gaussianx](https://github.com/LionSR/gaussianx). The circuit first prepares a state with low energy. Every time step of length $\tau=0.375/t$ then applies

$$
e^{-iU\tau D/2}\thinspace e^{i\tau K_2}\thinspace e^{i\tau K_1}\thinspace e^{-iU\tau D/2},
$$

where $D=\sum_in_{i\uparrow}n_{i\downarrow}$, and $-(K_1+K_2)$ is the hopping term of $H$ with the phase factor $e^{iA}$ averaged over the step. In each of the two parts, electrons with opposite spins hop on different plaquettes. As in the experiment, we average over the four combinations of periodic and antiperiodic boundaries. The two lattices of 16 sites have the periods $(4,0),(0,4)$ and $(4,2),(0,4)$. We quote the mean of the two and use their difference as the numerical error.

**Other calculations.** The circuit without light and the pulse in 12 steps start from the same prepared state. Without light, every step has the plain hopping. In 12 steps, the phase factor is averaged over each of the shorter steps, and the evolution after the pulse uses steps of the same length.

**Measured values.** The raw values are averages over the released shots, with their standard errors. The measurement cannot distinguish a doublon from an empty site, so the doublon density is half of the density of both together. The mitigated values of the two quantities are not part of the release. We read those of the staggered sum from the graphics of Fig. S19 and take those of the density from Table S4. The former seem to be normalized differently from the raw values, by a factor 36/35, which is less than a quarter of their error bars.

**Counting.** A prediction of the exact circuit agrees with a measured value if it lies within the published error bar. This holds for seven of the eight mitigated values and for one of the 18 raw values in Figs. 1 and 2b. The device did not run the other two calculations, so we do not count their agreement with the data.

## Checks

- **Published values without noise.** The paper gives nine exact values of single correlations on the 4 × 4 lattice, from before the pulse to one step after it. Three of them do not depend on the site from which the displacement is measured, and our calculation gives the same numbers to seven decimal places. The other six belong to one particular site. Our averages over all sites differ from them by at most 0.0004. For 36 sites the paper gives the correlation of nearest neighbours before the pulse, 0.0173, and we obtain 0.0174 on 16 sites.
- **Other software.** On eight sites, the circuits with two and three steps agree with the library QuSpin to $3\times10^{-15}$ for 128 sets of correlations.
- **Separate program.** For 16 sites, a program that was written independently for an audit of this comparison gives the same correlations in all circuits with two steps in the pulse, within its single precision. For the circuits with 12 steps this was checked for two of the eight combinations of lattice and boundaries.
- **Programs on the device.** The five programs that were sent to the device contain the angles that we use. This test does not compare their signs and their order.
- **Released data.** The released correlations agree with our averages over the shots.

All checks with their numbers are in `supplementary/checks.md`, and `supplementary/panels.md` discusses the panels one by one.

## Limits

- **Lattice.** The device has 36 sites and the calculation 16. We tested the effect of the size only up to 20 sites. A [public estimate](https://github.com/quantum-advantage-tracker/quantum-advantage-tracker.github.io/issues/259#issuecomment-6320169375) for 36 sites agrees with our staggered sum after the pulse, but it has not been reviewed.
- **Noise.** We do not simulate the noise. We use only that random errors weaken correlations and drive the state towards a random one. Large systematic errors could act differently. In a test on 16 sites without light, hopping angles that are 20% too large give about half of the measured correlation between diagonal neighbours, and a doublon density of 0.20 instead of the measured 0.28 (`supplementary/audit.md`).
- **No measurement without light.** All statements about the circuit without light come from the calculation.
- **Hopping after the pulse.** The text of the paper implies the opposite sign of the hopping after the pulse, compared with the released programs. We follow the programs, which ran on the device. An exact value of the paper for one step after the pulse agrees with this choice and excludes the other sign. The values directly after the pulse do not depend on it.
- **Not compared.** The experiments with doped and with bilayer lattices in the same paper.
