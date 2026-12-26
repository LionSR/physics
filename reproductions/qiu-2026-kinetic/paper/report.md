# Spins around holes and doublons with diagonal hopping: three theories and one experiment

A comparison with L. Qiu, R. Groth et al., *Imaging the Interplay of Kinetic and Superexchange Magnetism in the t–t′ Hubbard Model*, [arXiv:2612.33146v1](https://arxiv.org/abs/2612.33146v1).

Sirui Lu. Draft 0.1.0, December 2026. The authors of the experiment were not involved.

**Summary.** A charge that moves through a magnet rearranges the spins around it. Qiu et al. observe this with atoms in an optical lattice, around empty sites (holes) and around doubly occupied sites (doublons), when the atoms can also hop along the diagonals. We compare the measured spin correlations with three theories. Thermal equilibrium of the Hubbard model explains the main trends, once the correlation of neighbouring spins has fixed the temperature. But two spins on opposite sides of a hole are more antiparallel in the experiment than in equilibrium, for a reason that is not known. A simpler theory, in which the atoms move independently of each other, misses the effect of the moving dopants. The tensor network published with the experiment gives the same temperatures as our calculation for holes. For doublons its temperatures are too low.

## The experiment

In the Hubbard model, atoms hop between neighbouring sites of a square lattice, and two atoms on the same site repel each other. With one atom per site and at low temperature, neighbouring spins are antiparallel. Removing atoms creates holes, and adding atoms creates doublons. Both are mobile, and each of their hops moves a spin.

The experiment adds a weaker hopping along the diagonals, which turns every plaquette into triangles. On a triangle, a dopant can reach the same site along two paths. For a hole, the two paths reinforce each other if the other two spins are antiparallel. For a doublon, they do so if these spins are parallel. Holes and doublons should therefore act differently on the spins around them. The experiment takes snapshots of all atoms and determines how two spins are correlated: anywhere in the lattice, next to one dopant, and next to a pair of dopants.

## Results

### Thermal equilibrium explains the main trends

Figure 1 compares nine correlation functions with the theories. The correlation of nearest neighbours (panel 2A) fixes the temperature of the experiment, so it cannot test the calculation of equilibrium. The other eight panels test it without a further parameter.

Equilibrium (thick lines) gives the trends that the paper reports. The correlation along the diagonal (2B) falls faster with holes than with doublons. At distance two (2C), the correlation changes sign on the doublon side, at the measured doping. The spins on opposite sides of a dopant (3E) are antiparallel. This pair shows the motion most directly, because around a dopant at rest the two spins belong to the same sublattice and would be parallel. The agreement is not complete: on average the deviations are two to four times the error bars (Table 1), and some of them are systematic. The diagonal correlation (2B) at larger doping is one example. It is too high in equilibrium, and in the published tensor network by the same amount.

![Nine panels with spin correlations against doping. Circles show the experiment, thick lines thermal equilibrium, dotted lines the mixture of Gaussian states and dashed lines the published tensor network.](fig1.png)

**Figure 1. Nine spin correlations against doping.** Holes are on the left of each panel ($\delta<0$), doublons on the right ($\delta>0$). The panels have the names of the paper. In the sketches, a line joins the two spins that are compared, and open circles are dopants. Positive values mean parallel spins. In panels 3C, 3D, 4C and 4D the correlation without regard to dopants is subtracted. Panel 3F compares two patterns of the four spins around a dopant, the one in the sketch with the alternating one. Circles: experiment. Thick lines: thermal equilibrium on 8 × 8 sites at the temperature of the experiment. Dotted lines: mixture of Gaussian states at the same temperature. Dashed lines: published tensor network on a 16 × 4 cylinder, at $T=t/4$ for all dopings. The light bands show the same calculation for temperatures from $0.20t$ to $0.33t$. Panel 2A determines the temperature and therefore has no thick line.

**Table 1. Mean absolute deviation from the experiment** for the panels of Fig. 1. The error bar is the median of the measurement. Equilibrium and the mixture have the temperature of the experiment, the tensor network has $T=t/4$ at every doping. Of the 158 values that equilibrium predicts, 39 lie within the published error bar and 85 within two combined standard errors. For the mixture these numbers are 7 and 17 of 192. The tensor network has 25 of the 158 values within the error bar and 56 within twice the error bar.

| Panel | Correlation | Points | Error bar | Thermal equilibrium | Mixture of Gaussian states | Published tensor network |
|---|---|---:|---:|---:|---:|---:|
| 2A | Nearest neighbours | 34 | 0.0018 | sets T | 0.1032 | 0.0132 |
| 2B | Diagonal neighbours | 34 | 0.0018 | 0.0051 | 0.0211 | 0.0086 |
| 2C | Distance two | 34 | 0.0019 | 0.0035 | 0.0113 | 0.0071 |
| 3C | Square bond | 15 | 0.0014 | 0.0052 | 0.0074 | 0.0060 |
| 3D | Diamond bond | 15 | 0.0019 | 0.0070 | 0.0417 | 0.0066 |
| 3E | Across a dopant | 15 | 0.0033 | 0.0101 | 0.0429 | 0.0090 |
| 3F | Split over alternating | 15 | 0.032 | 0.068 | 0.096 | 0.073 |
| 4C | Opposite an axial pair | 15 | 0.0067 | 0.0124 | 0.0475 | 0.0210 |
| 4D | Across a diagonal pair | 15 | 0.0089 | 0.0211 | 0.1104 | 0.0172 |

### Across holes the measured spins are more antiparallel

Across a single hole (3E), the measured correlation is about twice the calculated one, and next to half filling the ratio is still larger. The bond between two diagonal holes (4D) is also more antiparallel in the experiment. This does not hold for every bond around a hole: the square bond (3C) is less antiparallel than in equilibrium at intermediate doping.

Colder atoms do not resolve this. The published tensor network passes through the points for two diagonal holes (4D), but its line has the temperature $T=t/4$, and on the hole side the experiment is warmer. At the temperature of the published curve our calculation passes through the same points. At this temperature, however, the correlation of nearest neighbours (2A) would be too strong, and the correlation across a single hole would hardly change.

Two imperfections of the detection could contribute: pairs of holes and doublons that recombine before the image is taken, and a small error of the detection fidelity. By our estimate both together explain about half of the deviation across a hole near half filling, and a quarter or less beyond a doping of 0.1. The cause is open. A test with other models of the detection needs the snapshots, and so far only the source data of the figures have been announced.

### The sign of the difference between holes and doublons does not tell the theories apart

The central result of the experiment is that holes and doublons act differently on the spins. Figure 2 shows this difference at equal distance from half filling. All three theories have the measured sign in every panel and at every doping, even the one with independent atoms, whose difference across a dopant is almost zero. Agreement in the sign is therefore not a test of these theories.

The size of the difference is. Near half filling, equilibrium gives a difference that is too large for three of the four quantities around a single dopant (3C, 3E, 3F). Part of this can come from the detection, because the correction used in the paper gives the smallest difference of all that its authors tested. For the bond between two diagonal dopants (4D) it is too small at all dopings.

![Six panels with the difference between holes and doublons against the distance from half filling, for the experiment and the three theories.](fig2.png)

**Figure 2. Holes minus doublons at equal distance from half filling,** for the quantities next to dopants. Symbols and lines as in Fig. 1. The band is the statistical error of thermal equilibrium.

### Independent atoms miss the effect of a moving dopant

In a Gaussian state, every atom moves independently of the others. A mixture of such states with positive weights can be sampled at any doping, whereas the cost of the exact calculation grows rapidly at low temperature. The mixture would therefore be useful if it were accurate. The dotted lines in Fig. 1 show that it is not. At half filling it gives half of the measured correlation between neighbours. The antiparallel spins across a dopant are absent, because they need a joint motion of the dopant and the spins.

A better choice of the weights cannot repair everything. Averaged over a region as large as that of the experiment, every mixture of Gaussian states that is symmetric under spin rotations obeys

$$
C^{(2)}(1)+\tfrac12\thinspace C^{(2)}(\sqrt2)\ge-0.187.
$$

Such a mixture can have strongly antiparallel neighbours only if the spins along the diagonals are strongly parallel. Near half filling the measured correlations violate this inequality. The proof is part of the [note on mobile dopants](https://github.com/LionSR/physics/blob/main/papers/mobile-dopants/supplementary/bound.md) in this repository.

### On the doublon side the experiment is warmer than published

The paper and this work read the temperature from the same measured correlation, but calculate it for different lattices: the paper for a cylinder with a circumference of four sites, this work for a torus of 8 × 8 sites. For holes, both give the same temperatures (Fig. 3). For doublons, ours are higher, by about half at the largest dopings, because the cylinder underestimates the correlation there. The paper itself states that its temperatures are biased low away from half filling, because the calculation has not fully converged. This applies to both signs of the doping, so the agreement for holes could be weaker for a converged calculation. On the torus, the atoms become warmer away from half filling on both sides, and the two sides differ less than in the paper.

![Left: nearest-neighbour correlation against doping at three temperatures for the torus and the cylinder. Right: temperatures inferred from it, which agree for holes and differ for doublons.](fig3.png)

**Figure 3. Temperature of the experiment.** Left: correlation of nearest neighbours, measured (circles) and calculated at three temperatures on the 8 × 8 torus (solid) and on the published 16 × 4 cylinder (dashed). Right: temperature at which the calculation equals the measurement.

## Methods

**Model.** The Hamiltonian is

$$
H=-\sum_{ij\sigma}t_{ij}c_{i\sigma}^\dagger c_{j\sigma}+U\sum_i n_{i\uparrow}n_{i\downarrow}-\mu\sum_i n_i
$$

on a square lattice with periodic boundaries. The hopping $t_{ij}$ is $t$ between nearest neighbours, $t'=0.14t$ along both diagonals and $t''=-0.027t$ over two sites along the axes, and the interaction is $U=11.2t$. These are the calibrated values of the experiment. There the hoppings along the two diagonals differ by $\pm0.013t$, and we use their mean. The doping is $\delta=n-1$, where $n$ is the number of atoms per site. We set $\hbar=k_B=1$.

**Quantities.** The spin correlation at a distance $\mathbf d$ is $C^{(2)}(\mathbf d)=4(\langle S^z_iS^z_{i+\mathbf d}\rangle-\langle S^z_i\rangle\langle S^z_{i+\mathbf d}\rangle)$. $C^{(3)}$ and $C^{(4)}$ are the same correlation next to one dopant or a pair of dopants, minus $C^{(2)}$. $\tilde C^{(3)}$ omits this subtraction. $E_{\mathcal S}/E_{\mathcal A}$ is the frequency of the split pattern (up, up, down, down) around a dopant divided by that of the alternating pattern (up, down, up, down), relative to the same ratio around a spin.

**Thermal equilibrium.** We replace the interaction by Ising fields $s$, one for every site and every step of imaginary time. For fixed fields the atoms move independently, and their evolution is a Gaussian operator $\hat\rho_s$ with trace one and a weight $w_s$. The sum over all fields is the thermal state,

$$
\frac{e^{-H/T}}{Z}=\frac{\sum_s w_s\thinspace\hat\rho_s}{\sum_s w_s},\qquad w_s=\det\bigl(1+B_\downarrow(s)\bigr)\det\bigl(1+B_\uparrow(s)\bigr),
$$

where $B_\sigma(s)$ is the product of all time steps for one spin state. This is determinant quantum Monte Carlo. The sum is exact for a vanishing time step. Its price is that the weights can have either sign and that the operators $\hat\rho_s$ need not be density matrices. The sampler draws $s$ with probability proportional to $|w_s|$ and averages Wick's theorem with the sign of $w_s$. The required number of samples grows with the inverse square of the mean sign, which limits the size of the lattice and the temperature.

**Mixture of Gaussian states.** [Cruz, Cirac and Wild](https://arxiv.org/abs/2611.19313v1) approximate the thermal state by a mixture of Slater determinants with positive weights (their Eq. 13). Every state with fixed occupations evolves for the imaginary time $1/(2T)$ as a single Slater determinant, and its squared norm is the weight. We sample this mixture on 8 × 8 sites. It has a preferred spin axis, so we also average over all directions of this axis, which gives another mixture of Gaussian states with positive weights.

**Published calculations.** The tensor network of the paper (tanTRG) describes a 16 × 4 cylinder with $t''=0$. Its lines in Figs. 1 and 2 have $T=t/4$, and its bands in Fig. 1 reach from $0.20t$ to $0.33t$. The paper also contains determinant Monte Carlo without regard to dopants, which serves as a check. We read both from the figures and did not repeat them.

**Temperature.** For each setting of the experiment we take the highest sampled temperature at which the calculated correlation of nearest neighbours equals the measured one. The doping bins of panels 3C to 4D contain snapshots from several settings. For these bins and for the mixture we use a smooth curve through the temperatures of the settings.

**From samples to predictions.** The samples cover 6 × 6 and 8 × 8 sites, several time steps, eight temperatures from $T=0.2t$ to $0.5t$ and both signs of the doping. On either side of half filling we fit every quantity by a polynomial in doping and temperature with corrections for the time step, the lattice and $t''$. We evaluate the fit for 8 × 8 sites and a vanishing time step. The samples have periodic or antiperiodic boundaries along each axis. Each of the four combinations has the same number of chains and contributes in proportion to its mean sign.

**Measured values.** The authors announce their data for the time of publication. Until then we use the positions of the markers in the vector graphics of version 1. The reading error is far below the error bars.

## Checks

- **Exact values.** On 3 × 3 sites the sampler agrees with exact diagonalization, with a chi-square of 1.1 per value for 264 values.
- **Published Monte Carlo.** For the correlations without regard to dopants, our fit agrees with the determinant Monte Carlo of the paper, with a chi-square of 1.3 per value for 93 values.
- **Published tensor network.** At its own temperature and couplings, and at dopings between 0.03 and 0.16, it agrees with our fit within 0.008 for panels 2B, 2C, 3C and 3D. The largest differences in the other panels are 0.013 (2A) and 0.012 (3E) for doublons, 0.023 (4C) and 0.018 (4D) for holes, and 0.14 for the ratio in 3F.
- **Fits.** With other orders of the polynomials the predictions of each panel change by less than 0.3 error bars in the median.
- **Boundaries.** With exactly equal weights for the four combinations of boundaries, no prediction changes by more than 0.06 error bars. This check used the raw samples, which are not part of this folder.

All checks with their numbers are in `supplementary/checks.md`, and `supplementary/panels.md` discusses the panels one by one.

## Limits

- **Equilibrium.** We assume a homogeneous thermal state. Beyond a doping of 0.2 the correlation of nearest neighbours depends weakly on temperature, so the temperature is uncertain there.
- **Lattice.** Below $T=0.285t$ we have samples of the larger lattice only close to half filling. For 12 of the 34 settings the change from 6 × 6 to 8 × 8 sites is therefore extrapolated from higher temperatures. We do not extrapolate to an infinite lattice. The paper estimates that an 8 × 8 torus overestimates short-range correlations by 1 to 3%.
- **Detection.** The measured values contain the published correction for detection errors. According to the paper, other models of the detection change $C^{(3)}$ by up to 0.02 and $C^{(4)}$ by up to 0.04, mainly in the first bins next to half filling.
- **Not compared.** The maps of all bonds around dopants (Figs. 3A, 3B, 4A and 4B) and the control lattice with weaker diagonal hopping.
