# Spins of neighbouring atoms in the Hubbard model: four theories on twelve sites and one experiment

A comparison with T. Chalopin et al., *Observation of emergent scaling of spin-charge correlations at the onset of the pseudogap*, [arXiv:2412.17801v2](https://arxiv.org/abs/2412.17801v2), published in [PNAS 123, e2525539123 (2026)](https://doi.org/10.1073/pnas.2525539123).

Sirui Lu. Draft 0.1.0, December 2026. The authors of the experiment were not involved.

**Summary.** Neighbouring spins in the Hubbard model tend to be antiparallel. Chalopin et al. measure with atoms in an optical lattice how this order weakens with temperature and doping. We compare the two shortest distances of all 119 data sets with an exact solution and three approximations on a periodic lattice of twelve sites. The paper obtained the temperatures from the same correlations, so the agreement of its own calculation with them is mainly a calibration. Near half filling, twelve sites describe nearest neighbours, but they overestimate the correlation of diagonal neighbours by about half. Among the approximations, only superpositions with a definite total spin stay close to the exact solution at low temperature. One result does not depend on any of these calculations. Near half filling and at low temperature, the measured correlations cannot come from a mixture of states with independently moving atoms, if the mixture prefers no spin direction.

## The experiment

In the Hubbard model, atoms hop between neighbouring sites of a square lattice, and two atoms on the same site repel each other. With one atom per site (half filling) and at low temperature, neighbouring spins are antiparallel. Empty sites (holes) and doubly occupied sites (doublons) weaken this order. At low doping the model also develops a pseudogap, a partial loss of electronic states near the Fermi energy that is known from the copper oxide superconductors. How it is connected with the spins has long been debated.

The experiment realizes the model with lithium atoms. A quantum gas microscope takes snapshots of the position and spin of every atom in a homogeneous region of 145 sites. The authors sort them into 119 data sets with different dopings and temperatures, and determine in each how two spins are correlated at every distance. They find that the strength of the antiferromagnetic order follows a single curve once the temperature is divided by a characteristic temperature, which depends on the doping and is comparable to the temperature at which the pseudogap opens. This result needs the correlations at all distances, and our comparison does not test it. We ask which calculations describe the two shortest distances.

## Results

### The same correlations set the temperature

An optical lattice has no thermometer. The authors therefore collect snapshots with similar correlations of nearest neighbours in one data set, and fit a Monte Carlo calculation for the Hubbard model on 16 × 16 or 10 × 10 sites to its correlations. The temperature is the only free parameter, and nearest and diagonal neighbours always enter the fit.

Our calculations take over the published temperature and doping and have no free parameter. They use a periodic lattice of only twelve sites, on which the model can be solved exactly and three approximations can be tested. Each comparison then answers a different question:

| Comparison | What it shows |
|---|---|
| Published Monte Carlo and experiment | A calibration. The temperature was chosen to achieve the agreement, so only the relation between the two correlations is a test |
| Exact solution and experiment | The effect of the small lattice, where the published Monte Carlo on larger lattices follows the data |
| Approximation and exact solution | The error of the approximation. The experiment does not enter |
| Approximation and experiment | Both errors together. They can add up or cancel |

### Twelve sites describe nearest neighbours but not diagonal ones

Figure 1 shows both correlations at three dopings. At half filling the exact solution (thick line) follows the measured correlation of nearest neighbours. With 10% doping it is weaker than measured by somewhat less than a tenth, and with 20% by about a sixth. The diagonal correlation near half filling is too strong by about half.

![Six panels with the correlation of nearest neighbours and of diagonal neighbours against temperature, at half filling and at dopings of 10 and 20 percent. Symbols show the experiment and lines the calculations.](fig1.png)

**Figure 1. Correlations of neighbouring spins against temperature.** Top: nearest neighbours. Negative values mean antiparallel spins. Bottom: diagonal neighbours. Circles and squares: experiment, for data sets within 1% of the doping above the panel. Thick line: exact solution on twelve sites. Dashed, dash-dotted and dotted lines: three approximations on the same twelve sites. Gray band: published Monte Carlo calculation, fitted to the data through the temperature. At half filling two of the approximations leave the panels at low temperature.

The excess on the diagonal is not a failure of the Hubbard model, because the published calculation on larger lattices does not have it. It is not a matter of temperature either. In Fig. 2b the two correlations are plotted against each other, so that the temperature drops out. The line of the exact solution lies above all measured points, and no other choice of the temperature would bring it down to them.

Figure 2c shows one reason. Two diagonal neighbours have parallel spins because both are antiparallel to the nearest neighbours that they share. On a large lattice they share two. The lattice of twelve sites is so small that along one of its two diagonals they share four, so the average is three instead of two. A calculation with spins alone on the same twelve sites shows the effect. At high temperature the correlation along the diagonal with four shared neighbours is almost twice the other one, which raises the average by one half. At low temperature it is only about a fifth stronger, because the spins are then correlated across the whole small lattice, which affects both diagonals.

This explanation is ours, and it is incomplete. In the Hubbard model the excess is not always one half. For dopings of 3 to 14% it grows from about 40% at the lowest temperatures to more than 70% at the highest. For spins that cannot move the excess is smaller at every temperature (`supplementary/checks.md`), so the motion of the atoms must add to it.

![Left: correlation against distance for one data set, with the exact solution on twelve sites at the two shortest distances. Middle: diagonal against nearest-neighbour correlation for the experiment and all calculations. Right: the lattice of twelve sites with the shared neighbours of two sites.](fig2.png)

**Figure 2. Effect of the small lattice at half filling.** (a) Correlation against distance for one data set. The alternating sign is removed, so that antiferromagnetic order gives positive values. Diamonds: exact solution on twelve sites. (b) The two correlations against each other. The filled circle is the data set of panel a, and the diamonds mark its temperature on the calculated lines. (c) The twelve sites, repeated periodically. Equal symbols are the same site. The diagonal neighbours A and B share the four nearest neighbours 1 to 4.

A second deviation on the diagonal is not an effect of the small lattice. At dopings of about 20% and more the correlation is weak and changes sign. In 24 of 25 data sets the measured value then lies below the published Monte Carlo, by 0.01 on average. A deviation in the same direction and of similar size occurs in [another experiment](https://github.com/LionSR/physics/blob/main/reproductions/qiu-2026-kinetic/paper/report.md) of this collection, with other couplings and compared with another calculation. The cause is open.

### Single determinants order too strongly

The approximations describe the thermal state by Slater determinants, the states of atoms that move independently of each other. They start from every possible arrangement of the atoms on the lattice and cool it by an evolution in imaginary time. The simplest one follows each arrangement with a single determinant (dotted lines). A determinant keeps the spin axis of its first arrangement, and we compare the correlation along this axis. Above a temperature of about half the hopping it differs from the exact solution by about 0.01 on average. At lower temperature both correlations become far too strong near half filling, because the spins order along the axis. In the thermal state all directions are equivalent. The agreement at high temperature therefore holds for this axis only. Perpendicular to it, the determinants have much too little correlation, for example only a fifth of the exact value for nearest neighbours at half filling and $T/t=0.69$ (`supplementary/audit.md`).

Superpositions with 20 determinants from an evolution in real time (dash-dotted lines) keep the axis as well. Along it they are better at high temperature, but hardly at low temperature. The third approximation (dashed lines) takes the determinants from the evolution in imaginary time and adds one for every exchange of two neighbouring spins. It also projects the superposition on states with a definite total spin and counts all orientations of this spin equally, so that no direction is preferred. At low temperature it reduces the average error by a factor of more than ten, and by less at strong doping. These changes were made together, so we cannot say which of them matters most.

### Part of the best agreement is a coincidence

**Table 1. Mean absolute deviations** over all 119 data sets. The mean signed difference is in parentheses. It is positive if the calculated antiferromagnetic correlation is the stronger one. The last column counts the values within the error bar of the experiment, whose median is 0.007 for nearest and 0.004 for diagonal neighbours. The published Monte Carlo deviates by 0.003 and 0.006, but it was fitted to these values and is not ranked.

| Neighbours | Theory | From the exact solution | From the experiment | Within |
|---|---|---:|---:|---:|
| Nearest neighbours | Exact, twelve sites | 0 | 0.0115 (−0.0091) | 48 |
| Nearest neighbours | Spin-projected superpositions | 0.0073 (−0.0040) | 0.0161 (−0.0130) | 25 |
| Nearest neighbours | Real-time superpositions | 0.0624 (+0.0601) | 0.0608 (+0.0511) | 20 |
| Nearest neighbours | Single determinants | 0.0644 (+0.0588) | 0.0665 (+0.0497) | 13 |
| Diagonal neighbours | Exact, twelve sites | 0 | 0.0246 (+0.0233) | 10 |
| Diagonal neighbours | Spin-projected superpositions | 0.0099 (−0.0066) | 0.0171 (+0.0167) | 15 |
| Diagonal neighbours | Real-time superpositions | 0.0788 (+0.0787) | 0.1020 (+0.1020) | 3 |
| Diagonal neighbours | Single determinants | 0.0878 (+0.0878) | 0.1110 (+0.1110) | 2 |

On the diagonal, the spin-projected superpositions are closer to the experiment than the exact solution. This is not a merit of the approximation. The small lattice makes the correlation too strong, the approximation makes it weaker, and the two errors cancel in part. For nearest neighbours the exact solution is closer to the experiment.

A free temperature would hide errors in a similar way. The lines of all four calculations lie close together in Fig. 2b. If every calculation could choose the temperature at which it reproduces the measured nearest neighbours, single determinants would look almost as good as the exact solution near half filling. Their temperature would be too high, by about 40% on average for the colder data sets. The calculations differ clearly only because the temperature comes from elsewhere.

### Independent atoms cannot produce the correlations near half filling at low temperature

An average over all spin directions, or better weights, might seem to be enough to repair the single determinants. The measurement itself excludes this near half filling and at low temperature. A Slater determinant is a Gaussian state, in which every atom moves independently of the others. Two spins in such a state are correlated for one of two reasons. The first is a fixed pattern of the spins. If neighbouring spins are strongly antiparallel in it, spins at larger distances are strongly correlated as well. The second is an atom that is shared between two sites. An atom that is divided among four neighbours contributes little to each of them. The measured correlations are strong between nearest neighbours and fall off quickly with distance (Fig. 2a), which fits neither reason.

This argument leads to a strict limit for a weighted sum $B$ of the correlations at the five shortest distances. Every mixture of Gaussian states with positive weights that prefers no spin direction has $B\ge-1/3$. Figure 3 shows $B$ for all data sets. In 21 of them it lies below the limit even if all error bars are used in favour of the mixture. Their dopings are below 8%, and their temperatures are up to 0.4 times the hopping. Neither a calculated correlation nor the temperature enters this result.

![Weighted sum of five measured correlations against temperature for all data sets. Near half filling and at low temperature the points lie in the shaded region that is excluded for mixtures of Gaussian states.](fig3.png)

**Figure 3. Limit for mixtures of Gaussian states.** Weighted sum $B$ of the measured correlations at the five shortest distances, for all 119 data sets. The bars add the error bars of all five correlations in the same direction. No mixture of Gaussian states that is symmetric under spin rotations lies in the shaded region.

The authors use correlations of up to five particles to show that the atoms are strongly correlated. According to the limit, pairs of spins already show this near half filling and at low temperature. Superpositions of determinants are not mixtures and need not obey the limit. The same holds for the Monte Carlo calculation, whose sum contains Gaussian operators that are not density matrices.

## Methods

**Model.** The Hamiltonian is

$$
H=-t\sum_{\langle ij\rangle\sigma}\bigl(c_{i\sigma}^\dagger c_{j\sigma}+c_{j\sigma}^\dagger c_{i\sigma}\bigr)+U\sum_i n_{i\uparrow}n_{i\downarrow}
$$

with the hopping $t$ between nearest neighbours and the interaction $U=6.5t$ of the experiment. The lattice of twelve sites repeats after the displacements $(2,-2)$ and $(3,3)$. The doping is $\delta=n-1$, where $n$ is the number of atoms per site. We set $\hbar=k_B=1$.

**Quantities.** The spin correlation at a distance $\mathbf d$ is $C(\mathbf d)=4(\langle S^z_iS^z_{i+\mathbf d}\rangle-\langle S^z_i\rangle\langle S^z_{i+\mathbf d}\rangle)$, averaged over all sites and all directions with the same length. $C(1)$ belongs to nearest and $C(\sqrt2)$ to diagonal neighbours.

**Thermal state.** With $N$ atoms, the thermal average of an observable $O$ is a sum over all arrangements $x$ of the atoms,

$$
\langle O\rangle_N=\frac{1}{Z_N}\sum_x\langle v_x|O|v_x\rangle,\qquad |v_x\rangle=e^{-H/2T}|x\rangle,\qquad Z_N=\sum_x\langle v_x|v_x\rangle .
$$

The exact solution, the single determinants and the real-time superpositions evaluate the complete sum and differ only in $|v_x\rangle$. The spin-projected superpositions use a shorter sum that counts the same number of states (see below). The averages for $N=0$ to 24 are then combined with the weights $Z_Ne^{\mu N/T}$. The chemical potential $\mu$ is chosen for each theory and data set such that the mean density is the measured one.

**Exact solution.** [QuSpin](https://quspin.github.io/QuSpin/) gives all levels of the Hamiltonian in sectors with fixed momentum and fixed symmetry under spin reversal.

**Single determinants.** The vector $|v_x\rangle$ is one Slater determinant, which follows the evolution in imaginary time by the time-dependent variational principle. This is Eq. (13) of [Cruz, Cirac and Wild](https://arxiv.org/abs/2611.19313v1), who tested it on particles without spin. We evaluate the correlation of the spin components along the axis of $|x\rangle$, here and for the real-time superpositions.

**Real-time superpositions.** This is Eq. (14) of the same paper. The state $|x\rangle$ and 20 determinants from its evolution in real time, at intervals of $0.05/t$, span a small space. The Hamiltonian is projected on this space, and $e^{-H/2T}|x\rangle$ is calculated there.

**Spin-projected superpositions.** This is our extension. The small space is spanned by $|x\rangle$, by ten determinants from its evolution in imaginary time at intervals of $0.1/t$, and by one determinant for every pair of neighbouring opposite spins, which starts with these two spins exchanged and evolves for the imaginary time $0.5/t$. All are projected on states with a definite total spin $S$. The sum contains only arrangements with equal numbers of both spins, or with one more spin up if $N$ is odd, and every projected state counts $2S+1$ times, once for every orientation of its spin. In this approximation the complete sum would give other correlations (`supplementary/audit.md`).

**Published Monte Carlo.** The release of the experiment contains the fitted result of determinant quantum Monte Carlo for every data set. For the 17 data sets with $T\lt t/4$, all of them doped, the authors extrapolated the calculation to lower temperature. Between the calculated dopings and temperatures they interpolate linearly. This makes the curves of two data sets at half filling and $T/t\approx0.7$ to 0.8 too strong (`supplementary/panels.md`).

**Limit for mixtures.** The weighted sum is

$$
B=\frac{1}{36\cdot145}\sum_d k_dM_d\thinspace C(d),
$$

where $d$ runs over $1,\sqrt2,2,\sqrt5,\sqrt8$ with the factors $k_d=24,16,6,4,1$, and $M_d$ is the number of ordered pairs at this distance among the 145 sites. The proof of the limit is in `supplementary/bound.md`.

**Comparison.** All theories are compared with the same 238 values from the [data release](https://doi.org/10.17617/3.QRVUYR) of the authors. They belong to Figs. 2a and S6 of the paper. The error bars are 68% bootstrap intervals.

## Checks

- **Exact solution.** For one and two atoms on the twelve sites, an independent program gives the stored weights and correlations up to rounding errors.
- **Holes and doublons.** The model is symmetric under the exchange of holes and doublons. The single determinants were calculated for all particle numbers, and their correlations obey this symmetry within $10^{-6}$.
- **Temperature and doping.** The published errors of the temperature change the exact correlations by less than half an error bar in the median. Every data set contains snapshots from a doping interval of 5%. An average over this interval hardly changes the comparison of the exact solution with the experiment.
- **Limit for mixtures.** A perfect antiferromagnet, averaged over all directions, is a mixture of Gaussian states and has $B=-0.32$, just above the limit. A pattern of pairs with total spin zero is not such a mixture and has $B=-0.61$. Random Gaussian states on two and three sites obey the inequality behind the limit.

`supplementary/checks.md` has all checks with their numbers, and `supplementary/panels.md` the deviations of all 119 data sets.

## Limits

- **Twelve sites.** The largest distance on this lattice is $\sqrt5$, whereas the measured correlations extend over several sites. The lattice cannot show how their range grows at low temperature, which is the basis of the scaling in the experiment. It also cannot show whether an approximation stays accurate on larger lattices. In a [related study](https://github.com/LionSR/physics/blob/main/papers/mobile-dopants/supplementary/method.md) with a stronger interaction, the error of the spin-projected superpositions grows with the lattice.
- **Equilibrium.** All calculations assume a homogeneous thermal state. The paper finds no significant inhomogeneity within the region at half filling.
- **Convergence.** The two superpositions were calculated with one choice of the determinants. The evolution in real time ends at $1/t$, whereas the authors of the method use longer times. In a test for the audit with times up to $4/t$, the large error at low temperature remained (`supplementary/audit.md`).
- **Interaction.** We use the central value of $U/t=6.5(5)$ and neglect the hopping over two sites, which is 3.5% of $t$ according to the paper.
- **Statistics.** Neighbouring data sets share snapshots, so the numbers of values within the error bars and below the limit have no joint significance.
- **Assumptions of the limit.** All spin directions are taken as equivalent, and all pairs in the region as equally weighted. We chose the weights of $B$ when the measurement was known. The published values are corrected for lost atoms. Without this correction 13 data sets stay below the limit.
- **Not compared.** The scaling, the correlations around dopants and those of more than two spins (Figs. 3 to 5 of the paper).
