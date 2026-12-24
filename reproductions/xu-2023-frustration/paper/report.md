# Spin correlations from the square to the triangular lattice: three theories and one experiment

A comparison with M. Xu, L. H. Kendrick et al., *Frustration- and doping-induced magnetism in a Fermi-Hubbard simulator*, Nature **620**, 971 (2023), [arXiv:2212.13983v2](https://arxiv.org/abs/2212.13983v2).

Sirui Lu. Draft 0.1.0, December 2026. The authors of the experiment were not involved.

**Summary.** Atoms that repel each other and fill every site of a lattice once prefer opposite spins on neighbouring sites. On a square lattice all neighbours can be opposite. On a triangular lattice they cannot, and the magnet is called frustrated. Xu, Kendrick et al. turn one lattice into the other with a hopping along one diagonal, and they observe how the pattern of the spins changes. We compare the measured correlations with an approximation in which the atoms move independently of each other, a mixture of Gaussian states. In each of these states the spins point along one common axis. The theory gives the measured pattern, and the correlation along the diagonal changes its sign between the same two lattices as in the experiment. The strength of the correlations is wrong. With a fixed spin axis they are too strong and reach too far, above all on the nearly square lattice. Averaged over all directions of this axis, as the symmetry of the model requires, the correlation of nearest neighbours is only about half of the measured one. An exact simulation that was published with the experiment follows the measured structure factor much more closely. The errors therefore belong to the approximation and not to the Hubbard model.

## The experiment

In the Hubbard model, atoms hop between neighbouring sites of a lattice, and two atoms on the same site repel each other. With one atom per site (half filling) and strong repulsion the atoms can hardly move. They still gain energy from short visits to a neighbouring site. The exclusion principle allows such a visit only if the two atoms have opposite spins, so neighbouring spins prefer to be antiparallel.

The experiment starts from a square lattice, where the spins alternate like the colours of a chessboard, and adds a hopping $t'$ along one of the two diagonals. This diagonal joins sites of the same colour. Their spins are parallel in the alternating pattern, but the new hopping prefers them antiparallel. When $t'$ equals the hopping $t$ between axial neighbours, which are the nearest neighbours of the square lattice, the lattice is triangular. All six neighbours of a site are then equivalent, and no arrangement of the spins satisfies all of them.

Xu, Kendrick et al. prepare five such lattices with lithium atoms in two spin states and take images that resolve single sites. From these images they determine how two spins at a displacement $\mathbf d$ are correlated. They report that frustration weakens the correlations and shortens their range, and that the alternating pattern gives way to the pattern of the triangular lattice, in which neighbouring spins differ by 120°.

## Results

### One mixture can be read in two ways

The standard exact method for this problem is determinant quantum Monte Carlo. The authors determined the temperature with it, and Fig. 3 shows one of their results. On a frustrated lattice the method is expensive, because its random samples have weights of both signs that nearly cancel at low temperature. [Cruz, Cirac and Wild](https://arxiv.org/abs/2611.19313v1) proposed an approximation without this problem. It replaces the thermal state by a mixture of Gaussian states with positive weights. In every member of the mixture the atoms move independently of each other. We take the interaction and the temperature of each lattice from the paper and adjust nothing.

In every member the spins point up or down along one common direction, the spin axis. The Hubbard model does not prefer any direction, so in thermal equilibrium two spins must be correlated in the same way along every direction. A mixture with a fixed spin axis breaks this symmetry. If the axis is the measured spin component, the mixture shows its full correlation. Perpendicular to the axis it has almost none. An average over all directions of the spin axis restores the symmetry, but it keeps only about a third of the correlation. We show both, the mixture with a fixed spin axis and the averaged mixture.

### The diagonal correlation changes its sign between the same two lattices

The left panel of Fig. 1 shows the central observation. On the nearly square lattice, the spins at the two ends of the diagonal are parallel. On the nearly triangular lattice they are antiparallel. A change of sign somewhere in between is inevitable, because on the triangular lattice diagonal and axial neighbours are equivalent. Its position is a test. In the experiment it lies between $t'/t=0.57$ and 0.75, and both versions of the mixture place it in the same interval. A classical magnet at zero temperature would change the sign only at 0.84. The correlation at the displacement (2,1) also changes its sign between these two lattices, in the experiment and in the theory.

![Three panels with the spin correlation of diagonal neighbours, of axial neighbours and at the displacement (2,1) against the diagonal hopping. Circles show the experiment, dashed lines the mixture with a fixed spin axis and dotted lines the averaged mixture.](fig1.png)

**Figure 1. Spin correlations of three pairs of sites on five lattices.** The sketches show the two spins that are compared, and the diagonals with the hopping $t'$ as dotted lines. Positive values mean parallel spins. Circles: experiment. Dashed lines: mixture of Gaussian states with a fixed spin axis along the measured component. Dotted lines: the same mixture averaged over all directions of this axis. The lines only join the calculated points. In the shaded interval the measured correlation of diagonal neighbours changes its sign. The lattices also differ in interaction and temperature (Table 2). The paper takes the temperature from the correlation of axial neighbours.

The maps in Fig. 2 extend this agreement to all neighbours up to a distance of three steps. The alternating pattern of the square lattice turns into a ring of six antiparallel neighbours on the triangular one. Without the axial neighbours, which set the temperature, the maps contain 64 measured values. Of these, 34 exceed two error bars, and both versions of the mixture have the right sign for all of them. The signs therefore do not tell the two versions apart.

A possible reason for this success is that the competing contributions already exist for spins along a single axis. The direct exchange across the diagonal favours antiparallel spins, and the two paths over a common axial neighbour favour parallel ones. The average over the spin axis weakens both by the same factor, so it hardly moves the point where they balance.

![Twelve maps of spin correlations on four lattices for the experiment and both versions of the mixture. Filled circles are parallel and open circles antiparallel spins, and the area of a circle gives the strength.](fig2.png)

**Figure 2. Maps of the spin correlations.** Each panel shows how the spin in the centre (cross) is correlated with the spins around it. The area of a circle gives the strength. Filled circles are parallel spins, open circles antiparallel ones. The angle between the axes of the lattice is drawn larger from left to right, so that the last lattice looks triangular. Top: experiment. Middle: mixture with a fixed spin axis. Bottom: averaged mixture.

### The strength is wrong in both versions

Table 1 lists the deviations. For axial neighbours they have a clear meaning. The authors chose the temperature such that determinant quantum Monte Carlo gives the measured correlation of axial neighbours. In this panel a good approximation to the Hubbard model has to agree with the experiment, and a deviation shows the error of the approximation. With a fixed spin axis the correlation is too strong by half on the nearly square lattice and almost right on the nearly triangular one. The averaged mixture gives about half of the measured value on all five lattices.

The maps test both versions with the other pairs of sites, which do not set the temperature. With a fixed spin axis the mean deviation on the nearly square lattice is about twice as large as the correlations themselves. By the estimate with a simple magnet that is described below, about a third of this deviation comes from the small periodic lattice of the calculation. On the other three maps the deviation is about ten times smaller. The correlations are weaker there too, and on the last two lattices the deviation is still about as large as they are. The averaged mixture is closer to the experiment. On three of the four maps its deviation is about half as large or smaller, and on the map at $t'/t=0.57$ both are about equal.

**Table 1. Mean absolute deviation from the experiment** for the pairs of Fig. 1 and the maps of Fig. 2. The maps are scored without the central site and without the axial neighbours. "Error bar" is the median error of the measured values. "Size" is their mean absolute value, which is also the deviation of a theory without any correlation. "Within" counts the calculated values that differ from the measured one by less than its error bar. In the maps these are 17 of 64 values for the fixed spin axis and 32 for the averaged mixture. Such counts say little here, because zero correlation everywhere would reach 24.

| Correlations | Values | Error bar | Size | Fixed spin axis | Within | Averaged | Within |
|---|---:|---:|---:|---:|---:|---:|---:|
| Diagonal neighbours (1,1), five lattices | 5 | 0.0071 | 0.0746 | 0.0471 | 1 | 0.0322 | 0 |
| Axial neighbours (1,0), five lattices | 5 | 0.0053 | 0.1988 | 0.0515 | 0 | 0.1055 | 0 |
| Displacement (2,1), five lattices | 5 | 0.0050 | 0.0330 | 0.0369 | 0 | 0.0105 | 2 |
| Map at $t'/t=0.03$ | 16 | 0.0044 | 0.0597 | 0.1166 | 0 | 0.0129 | 4 |
| Map at $t'/t=0.57$ | 16 | 0.0058 | 0.0190 | 0.0109 | 7 | 0.0113 | 6 |
| Map at $t'/t=0.75$ | 16 | 0.0065 | 0.0117 | 0.0131 | 4 | 0.0053 | 9 |
| Map at $t'/t=0.97$ | 16 | 0.0045 | 0.0109 | 0.0113 | 6 | 0.0056 | 13 |

We attribute both errors to the way in which independent atoms carry their spins. When every site has one atom, a state of independent atoms is a pattern of separate spins, each with a direction of its own.

With a fixed axis, each spin of the pattern can only point up or down. A model of such spins is called an Ising magnet, and the mixture behaves like one. An Ising magnet with an exchange energy 13 to 22% below $4t^2/U$, the value for strong repulsion $U$, reproduces all correlations of the mixture within 0.007 (Methods). On a square lattice an Ising magnet orders if it is cold enough. For the first lattice this happens at $T=0.20t$, not far below the temperature of the experiment, $0.26t$. Spins that can turn in all directions do not order in two dimensions at any temperature above zero. Near the square lattice the correlations with a fixed axis are therefore too strong, and they decay too slowly with the distance (first column of Fig. 2). Frustration works against the order, and the other lattices are also warmer in units of the exchange energy. The deviation is therefore largest on the first lattice.

The averaged mixture lacks something else. In thermal equilibrium, neighbouring spins are antiparallel along all three directions of space at once. The extreme case is a singlet of two spins, which is an entangled state. The spins of a pattern are antiparallel along one axis only, and the average over this axis dilutes the correlation without adding the missing ones. The averaged mixture is therefore too weak for neighbouring spins. It also inherits the slow decay. On the first lattice it gives half of the measured correlation for axial neighbours, but from a distance of three sites on it is stronger than the experiment. An estimate with the Ising magnet attributes this excess to the small periodic lattice of the calculation.

### The height of the main peak gives too good an impression

The structure factor in Fig. 3 is the Fourier transform of a map and shows which periodic pattern prevails. The nearly square lattice has one peak at the point M, which belongs to the alternating pattern. The nearly triangular lattice has two lower peaks at K and K′, which belong to the 120° pattern. Both versions of the mixture follow this change.

For these two lattices the paper also shows determinant quantum Monte Carlo. Its temperature was adjusted to the axial neighbours, but the other correlations were not used. The simulation still follows the whole curve closely, although not within the error bars everywhere. The two versions of the mixture deviate about three to eight times as much. At the peaks the simulation deviates by about 5%, and at zero momentum (Γ) it agrees within the error bars. On the last lattice this is a weaker test, because most of the peak there comes from the site itself and its axial neighbours. The simulated maps, which version 1 of the paper shows as colours, support the agreement. For diagonal neighbours they lie within the error bars of Fig. 1 on all four lattices (`supplementary/audit.md`). The Hubbard model with the published parameters thus describes these data much better than the mixture, and the larger deviations of the mixture are errors of the approximation.

With a fixed spin axis the peak of the first lattice is more than twice as high as measured. In the averaged mixture it is only 12% too low, although the correlation of axial neighbours is 47% too weak. The peak adds up the correlations at all distances, and at larger distances those of the averaged mixture are not too weak. At Γ the structure factor measures how much the total spin fluctuates. Singlets do not contribute to it. The averaged mixture has more than twice the measured value on both lattices, which is another sign of the missing singlets.

![Two panels with the structure factor along a line in momentum space for the nearly square lattice, with one peak at M, and the nearly triangular lattice, with two peaks near K and K prime. The published simulation is close to the experiment everywhere. With a fixed spin axis the peaks are too high, and the averaged mixture is too high at Gamma.](fig3.png)

**Figure 3. Structure factor on a line through momentum space.** Left: nearly square lattice. Right: nearly triangular lattice. Circles: experiment. The error bars are smaller than the circles. Grey band: determinant quantum Monte Carlo, published with the experiment. Its width expresses the uncertainty of the parameters. Dashed and dotted lines as in Fig. 1, with statistical errors that are about as narrow as the lines.

## Methods

**Model.** The Hamiltonian is

$$
H=-\sum_{ij\sigma}t_{ij}c_{i\sigma}^\dagger c_{j\sigma}+U\sum_i n_{i\uparrow}n_{i\downarrow}
$$

on a square lattice, where $t_{ij}$ is $t$ between axial neighbours and $t'$ along the diagonal (1,1). We set $\hbar=k_B=1$.

**Quantities.** The spin correlation is $C_{\mathbf d}=4(\langle S^z_iS^z_{i+\mathbf d}\rangle-\langle S^z_i\rangle\langle S^z_{i+\mathbf d}\rangle)$, averaged over the sites $i$. The structure factor is $S(\mathbf q)=\sum_{\mathbf d}C_{\mathbf d}\thinspace e^{i\mathbf q\cdot\mathbf d}$.

**Calibration.** Table 2 lists the parameters that the paper gives. The hopping follows from the calibrated optical lattice. The authors obtained $U/t$ from separate images of clouds with more atoms. They compared the density of singly occupied sites and the axial correlation with determinant quantum Monte Carlo. At half filling they then chose $T/t$ such that this calculation gives the measured axial correlation. The method is exact on a small lattice apart from the time step and the statistical error. We use the central values.

**Table 2. Parameters of the five lattices**, from Extended Data Tables 1 and 2 of the [journal article](https://doi.org/10.1038/s41586-023-06280-5), which are Tables I and II of [version 1](https://arxiv.org/abs/2212.13983v1).

| $t'/t$ | $U/t$ | $T/t$ |
|---|---|---|
| 0.0265(3) | 9.7(6) | 0.26(1) |
| 0.26(1) | 8.9(4) | 0.33(1) |
| 0.57(3) | 8.2(2) | 0.34(2) |
| 0.75(3) | 8.2(3) | 0.32(3) |
| 0.97(4) | 9.2(5) | 0.39(4) |

**Mixture of Gaussian states.** The thermal state is a sum over all distributions $x$ of the atoms over the sites and the two spin states. In Eq. (13) of [Cruz, Cirac and Wild](https://arxiv.org/abs/2611.19313v1) each of them evolves over half the inverse temperature,

$$
e^{-H/T}=\sum_x e^{-H/2T}|x\rangle\langle x|\thinspace e^{-H/2T}\approx\sum_x w_x\thinspace|\psi_x\rangle\langle\psi_x| .
$$

The approximation replaces the exact evolution by the best evolution within Slater determinants, which are the Gaussian states with a fixed number of atoms. $|\psi_x\rangle$ is the final determinant. Its weight follows from the energy $E_x(\tau)$ on the way,

$$
w_x=\exp\Bigl(-2\int_0^{1/2T}E_x(\tau)\thinspace\mathrm d\tau\Bigr).
$$

The authors of the method tested it for atoms without spin and proposed the Hubbard model as an application.

**Fixed spin axis and average.** In all distributions $x$ the spins point up or down along $z$, and so do those of the determinants. The mixture with a fixed spin axis uses $4S^z_iS^z_j$ as in the experiment. The averaged mixture uses $\frac43\mathbf S_i\cdot\mathbf S_j$, which is the average of $4S^z_iS^z_j$ over a common rotation of all spins. Both use the same samples and weights, and the result is again a mixture of Gaussian states with positive weights.

**Sampling.** We sample $x$ on 8 × 8 sites with periodic boundaries and 64 atoms, with any number of up spins. Each lattice has 24 independent chains, half of them with an ordered and half with a random start. The program uses the library [gaussianx](https://github.com/LionSR/gaussianx).

**Ising magnet.** We solve it exactly on the same 8 × 8 sites, with the exchange energies $4t^2/U$ along the axes and $4t'^2/U$ along the diagonal. For each lattice we multiply both by one factor, which we fit to the mixture and not to the experiment. We also multiply the correlations of the magnet by the squared fraction of singly occupied sites in the mixture, 0.83 to 0.89, because the other sites carry no spin. The estimate for a large lattice uses the exact solution on an infinite square lattice. The same magnet shows how the uncertainties of Table 2 affect the calculated correlations.

**Structure factor.** The experimental points in Fig. 3 are those of Fig. 2d of the paper, read from its vector graphics. Version 1 says that the sum contains displacements up to a distance of 8 sites on the first lattice and 5 on the last. We obtain the published points and error bars from the maps if the sum contains all displacements with components up to 8 on the first lattice and only distances below 5 on the last, and if it leaves out all values smaller than about two thirds of their error bars. The arXiv versions do not mention this threshold, and we inferred it. With all values the points change by at most 0.05. The calculation uses all displacements of the periodic lattice, where a displacement by half the period counts equally for both directions.

**Measured values.** They come from the table "Source Data Fig. 2" of the journal. All error bars are one standard error. Figure 1 uses the averages over bonds in Fig. 2b of the paper, and Fig. 2 uses the maps in its Fig. 2a. The same bond can differ between them by up to 0.012, for a reason that we do not know.

**Published simulation.** The authors used determinant quantum Monte Carlo on 8 × 8 sites. We read the band in Fig. 3 from Fig. 2d of the paper. It belongs to the parameters of Table 2. For the correlations of Fig. 1 the paper shows simulations at one interaction and a narrow range of temperatures for all lattices. They do not correspond to Table 2, so we leave them out.

## Checks

- **Chains.** Chains with ordered and random starts agree. The statistical error is at most 0.59 of the experimental one, so no comparison is inconclusive.
- **Window of the structure factor.** With the same 37 displacements for the experiment and the theory, the peak of the first lattice remains twice as high with a fixed spin axis, and the averaged mixture remains 12% too low. Its value at Γ remains too high on all four lattices.
- **Two axes of the lattice.** On all four maps, the correlations measured along the two axes of the lattice both lie between those of the two versions of the mixture. The difference between them therefore does not explain the deviations.
- **Time step.** On the first and the last lattice, a test with smaller steps in imaginary time changes no correlation by more than 0.0001.
- **Version of the library.** In a short test, the pinned version of gaussianx gives the same chains as the version of 21 December 2026, when the tables were made.

All checks with their numbers are in `supplementary/checks.md`. `supplementary/panels.md` discusses the panels one by one, and `supplementary/derivations.md` contains the arguments about the symmetry, the change of sign and the Ising magnet.

## Limits

- **Approximation.** The size of its error is known only from comparisons such as this one. The explanations of the deviations are our interpretation.
- **Lattice.** The calculation has 8 × 8 sites, and the experiment averages over about 200. By the estimate with the Ising magnet, the periodic boundaries matter only for the nearly square lattice. There they raise the calculated correlations, little for neighbours and by up to a factor of two at the largest distances of Fig. 2.
- **Hopping.** The two axial hoppings of the experiment differ by 5 to 8%. We use the larger one for both, as the paper does in the ratios of Table 2.
- **Parameters.** The calculation uses the central values of Table 2. By the estimate with the Ising magnet, their uncertainties are far too small to explain the deviation of the averaged mixture for axial neighbours. With a fixed spin axis they reach at most about half of the deviation on the first four lattices. Because interaction and temperature differ between the lattices, the curves in Fig. 1 do not show the effect of the diagonal hopping alone.
- **Detection and trap.** We compare with the published values as they are and assume as many atoms as sites.
- **Not compared.** The measurements with more or fewer atoms than sites (Figs. 3 and 4 of the paper).
