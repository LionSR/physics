# Virtual hops in a cold Hubbard antiferromagnet: three theories and one experiment

A comparison with M. Xu et al., *A neutral-atom Hubbard quantum simulator in the cryogenic regime*, [Nature **642**, 909 (2025)](https://doi.org/10.1038/s41586-025-09112-w), [arXiv:2502.00095v2](https://arxiv.org/abs/2502.00095v2).

Sirui Lu. Draft 0.1.0, December 2026. The authors of the experiment were not involved.

**Summary.** Xu et al. cool atoms in an optical lattice until neighbouring spins alternate between up and down over the whole region that they observe. We compare the measured spin correlations with three theories. If every atom is replaced by its spin, the correlations at the published temperature are too strong at every distance. The atoms still hop to a neighbouring site and back, and an image that catches such a hop misses two spins. A first correction for these virtual hops removes most of the difference. It is somewhat too large, because it counts the hops only to lowest order and leaves out that they also change the state of the spins. Part of its agreement at large distances is accidental. The exact simulation published with the experiment agrees best. It also provides the temperature, and the comparison depends on this. At about three times this temperature, the theory with spins only agrees at most distances as well. Then only nearest neighbours and the empty sites in the images show the virtual hops.

## The experiment

In the Hubbard model, atoms hop between neighbouring sites of a square lattice, and two atoms on the same site repel each other. With one atom per site and a strong repulsion, the atoms stay on their sites and only their spins are free. Neighbouring spins prefer to be antiparallel, and near zero temperature this pattern extends over the whole lattice. Earlier experiments with a similar repulsion reached $T=0.25t$, where $t$ is the energy of hopping. At this temperature the calculated correlations nearly vanish at a distance of eight sites.

Xu et al. start from a lattice with two atoms on every site, a state with very little entropy. They split every site into two, which leaves one atom per site, and reach temperatures several times lower than before. The repulsion is $U=8.3(2)t$. Before a snapshot is taken, the lattice becomes so deep within 50 microseconds that the atoms stop where they are. The image shows only the sites with exactly one atom, because a site with two atoms looks as empty as a site without atoms. From 177 snapshots the authors determine how the spins of two sites are correlated, for all distances up to nine sites in a region with a radius of five sites. This correlation is 1 for spins that are always parallel, −1 for spins that are always antiparallel and 0 for independent spins. An empty site contributes 0.

With one atom per site the Hubbard model can still be simulated exactly. This case is therefore a test of the experiment, and also of simpler theories.

## Results

### An image that catches a virtual hop misses two spins

At this repulsion the atoms are not completely confined. Two neighbours with opposite spins can share a site for a short time before one of them returns (Fig. 1a). Atoms with equal spins cannot do so because of the Pauli principle. If the image catches such a virtual hop, both sites look empty and two antiparallel spins are missing. This weakens the measured correlation between the two sites, and also the correlation of each of them with all other sites. Two distant sites lose their spins independently, so the loss is nearly the same at all larger distances. To lowest order in $t/U$ it amounts to about a quarter. An exact simulation gives less at short distances, as shown below.

![Sketch of a virtual hop, and two graphs of the spin correlation against distance. With spins only the calculated correlation is above all measured points. With virtual hops it passes through most of them, below them at short and above them at large distances. The published simulation is closest.](fig1.png)

**Figure 1. Virtual hops and the spin correlation against distance.** **a**, Two neighbours with opposite spins share a site. In the image both sites look empty. **b**, Spin correlation, multiplied by −1 if an odd number of steps leads from one site to the other, so that alternating spins give positive values. Circles: experiment at $U=8.3t$. Lines: theories at the published temperature $T=0.046t$. **c**, Theory minus experiment. The error bars are one standard error. The simulation of the Hubbard model was published for 26 distances, $U=8t$ and 12 × 12 sites. We interpolate it between the published curves for $T=0$ and $T=0.1t$.

The simplest theory is the Heisenberg model. It keeps only the spins and a coupling $J=4t^2/U$ between neighbours, and it identifies the measured spin with the spin of the model. At the published temperature it is too strong at all 36 distances (Fig. 1b, c). The second theory uses the same samples of the same spin state, but it calculates what an image shows if it catches the virtual hops, to lowest order in $t/U$. This removes most of the difference, above all for nearest neighbours. The third theory is the exact simulation of the Hubbard model that the authors published with the experiment. It agrees best (Table 1).

**Table 1. Agreement with the measured correlations.** Number of distances at which the theory lies within the error bar, mean absolute difference and mean difference, for all 36 distances and for the 26 distances of the published simulation. The typical error bar is 0.019. The values of the simulation are interpolated in temperature. The last row uses the temperature at which the theory with spins only has the measured staggered moment. A dash means that the simulation was not published at all distances.

| Theory | Temperature $T/t$ | Within, of 36 | Mean absolute difference | Mean difference | Within, of 26 | Mean absolute difference | Mean difference |
|---|---:|---:|---:|---:|---:|---:|---:|
| Heisenberg model, spins only | 0.046 | 2 | 0.043 | +0.043 | 2 | 0.039 | +0.039 |
| Heisenberg model with virtual hops | 0.046 | 26 | 0.016 | +0.002 | 17 | 0.016 | −0.004 |
| Hubbard model, exact simulation (published) | 0.046 | – | – | – | 22 | 0.009 | +0.003 |
| Heisenberg model, spins only, at its own temperature | 0.15 | 28 | 0.013 | −0.003 | 20 | 0.014 | +0.000 |

### At most distances, a higher temperature can hide the virtual hops

The temperature of the atoms is not measured directly. The authors average the correlations, with the sign of Fig. 1, over all displacements of up to six sites. This average is the squared staggered moment. It measures how regularly the spins alternate, and a comparison with the simulation gives the temperature (Fig. 2a). The moment therefore does not count as agreement for any theory. The agreement of the simulation in Fig. 1 is not fully independent either, because the moment contains 18 of its 26 distances.

With each theory the same moment gives a different temperature. With spins only it is $T=0.15t$, about three times the published value and outside its error bar. At this temperature the theory agrees with the experiment at 28 of the 36 distances, no worse than the theory with virtual hops at the published temperature. Warmer spins and missing spins both weaken the correlations, and most distances cannot tell them apart. In the exact simulation, which has an edge like the experiment, the moment at this temperature is too small by nearly three error bars.

Nearest neighbours can tell them apart (Fig. 2b), because their correlation hardly depends on the temperature as long as the atoms are cold. With spins only it is too strong by more than two error bars at all temperatures in Fig. 2, and by about six at $T=0.15t$. The empty sites in the images, which the authors attribute to virtual hops, are a second sign. With spins only there would be none.

![Two graphs against temperature. Left: the squared staggered moment, which reaches the measured value at 0.046 in the published simulation, at 0.15 with spins only, and never with virtual hops. Right: the correlation of nearest neighbours, which is far above the measured value with spins only at all temperatures.](fig2.png)

**Figure 2. Two quantities against temperature.** **a**, Squared staggered moment. Circles mark the temperatures at which the theories have the measured value. With virtual hops the theory stays below this value and is within the error bar for all $T<0.086t$. **b**, Correlation of nearest neighbours, with the sign of Fig. 1. Grey bands: experiment with its error bar. The published simulation has $U=8.3t$ in **a** and $U=8t$ in **b**. The theory with virtual hops was calculated at four temperatures in **b**.

### The correction is too large, and a missing edge hides it

The theory with virtual hops overcorrects. At all six distances up to three sites, it lies below the exact simulation and below the experiment. It also predicts that 14% of the sites look empty, whereas the images show 11%.

The theory leaves out two things. Its formula contains only the lowest order in $t/U$, and with the higher orders virtual hops are rarer. This explains the deviations for empty sites and nearest neighbours. In addition, the hops create weak couplings between more distant spins. Compared with $J$ they are of order $(t/U)^2$, the same as the correction of the image. [Delannoy et al.](https://doi.org/10.1103/PhysRevB.72.115114) showed that such couplings strengthen the alternating pattern, whereas the missing spins weaken what is measured. This matters more at larger distances. An exact calculation for six sites separates the two effects ([supplementary/virtual_hops.md](../supplementary/virtual_hops.md)).

At larger distances part of the agreement is accidental. Our lattice has no edge, but the atoms fill a finite area. The published simulations with and without an edge show that an edge weakens the correlations at large distances (Fig. 3). Both of our theories lack this effect. In the theory with virtual hops it compensates the correction that is too large, and around six sites the two errors cancel. This explains at least a part of the trend in Fig. 1c, where this theory is too weak at short and too strong at large distances, although its mean difference nearly vanishes (Table 1). The clean comparison is at short distances. Beyond six sites even the simulation with an edge lies slightly above the experiment on average.

![Two graphs against distance. With virtual hops all correlations are lower than with spins only by about a quarter. In the exact simulation the reduction at short distances is smaller. At large distances it vanishes without an edge and grows with an edge.](fig3.png)

**Figure 3. Calculations for the same temperature and repulsion,** $T=0.1t$ and $U=8t$. **a**, Spin correlation as in Fig. 1. **b**, The same values divided by those with spins only. The published simulations of the Hubbard model have 16 × 16 sites with an edge (open boundaries) or without one (periodic boundaries). The two calculations with the Heisenberg model have 2,048 spins without an edge. The authors note that a small lattice without an edge makes the correlations at large distances too strong.

### Independent atoms without a preferred spin direction cannot give these correlations

The properties of states in which the atoms move independently of each other are easy to calculate. [Cruz, Cirac and Wild](https://arxiv.org/abs/2611.19313v1) therefore approximate thermal states by mixtures of such states with positive weights. If a mixture of this kind has no preferred spin direction, its correlations obey a limit, because an atom can share only a limited amount of correlation with all its neighbours together. The limit concerns the correlation $C$ of nearest and of diagonal neighbours. In a region with a radius of five sites, $C(1)+C(\sqrt2)/2$ is at least $-0.190$. The measured value is $-0.239$, and it stays below the limit even at the ends of both error bars. This test needs no temperature. The proof is in [supplementary/bound.md](../supplementary/bound.md).

## Methods

**Model.** The Hamiltonian is

$$
H=-t\sum_{\langle ij\rangle\sigma}\left(c_{i\sigma}^\dagger c_{j\sigma}+c_{j\sigma}^\dagger c_{i\sigma}\right)+U\sum_i n_{i\uparrow}n_{i\downarrow}
$$

with one atom per site. We set $k_B=1$ and give energies and temperatures in units of $t$. The measured spin is $m_i=n_{i\uparrow}-n_{i\downarrow}$, and the correlation is $C(\mathbf d)=\langle m_im_{i+\mathbf d}\rangle-\langle m_i\rangle\langle m_{i+\mathbf d}\rangle$. For a site with one atom $m_i=\pm1$, for an empty or doubly occupied site $m_i=0$. The figures show $(-1)^{d_x+d_y}C(\mathbf d)$, averaged over all displacements with the same length. The squared staggered moment is the mean of the same product over the 113 displacements with $|\mathbf d|\le6$, including $\mathbf d=0$.

**Spins only.** For $U\gg t$ the Hubbard model becomes the Heisenberg antiferromagnet

$$
H_J=J\sum_{\langle ij\rangle}\mathbf S_i\cdot\mathbf S_j,\qquad J=\frac{4t^2}{U}.
$$

We sample its thermal state with loop updates ([SpinMonteCarlo.jl](https://github.com/yomichi/SpinMonteCarlo.jl/tree/v1.2.2)) on a periodic lattice of 2,048 spins, at $U=8.3t$ and 26 temperatures up to $T=0.25t$. The measured spin is identified with $m_i=2S_i^z$.

**Virtual hops.** The second theory uses the same samples. Let $w=(t/U)^2$. To lowest order in $w$, the correlation in the image at a distance beyond nearest neighbours is

$$
C(\mathbf d)+2w\sum_{\mathbf e}\left[C(\mathbf d+\mathbf e)-C(\mathbf d)\right],
$$

where $\mathbf e$ runs over the four neighbours of a site and $C$ is the correlation of the Heisenberg model. For nearest neighbours one subtracts $w[1+C(\mathbf d)]$, because both sites belong to the same bond. For $\mathbf d=0$ one adds $4w[1+C(1)]$. In an ordered antiferromagnet $C(\mathbf d+\mathbf e)\approx-C(\mathbf d)$, so the correlations shrink by the factor $1-16w=0.77$. The derivation is in [supplementary/virtual_hops.md](../supplementary/virtual_hops.md). The formula assumes that the atoms stop before a virtual hop ends. The authors tested this by varying the time in which the lattice becomes deep. The correction of the spin state, which has the same order, is left out.

**Published simulation.** The authors simulated the Hubbard model at $U=8t$ on 12 × 12 sites with open boundaries, by determinant Monte Carlo at $T>0$ and by auxiliary-field Monte Carlo for the ground state. At half filling both methods are exact within their statistical errors, and the authors checked that the error of the time step is smaller. We did not repeat these calculations. For $T=0.046t$ we interpolate between the curves for $T=0$ and $T=0.1t$ and let all correlations follow the published temperature dependence of the moment.

**Temperature.** The source data give $T/t=0.046$ with the error interval from 0 to 0.102, which the paper rounds to $0.05^{+0.06}_{-0.05}$. We use the central value for all theories unless stated otherwise.

**Measured values.** The authors released the values of the figures with the journal article. We use all 36 distances of their Fig. 3d. A theory agrees at a distance if it lies within the published error bar. The numerical errors of our calculations are at most a fifth of the error bars.

## Checks

- **Formula for virtual hops.** On a ring of four sites the symmetry fixes the spin state, so the formula can be compared with the exact solution of the Hubbard model. The error falls by a factor of about 16 when $U$ is doubled, as expected for a formula that is correct to second order in $t/U$. Without its last term it falls only by a factor of about five.
- **Samples.** The correlation of nearest neighbours at the lowest temperatures is $-0.4463$, the value that follows from the known [ground-state energy](https://doi.org/10.1103/PhysRevB.56.11678) of the Heisenberg model.
- **Lattice size.** Between 512 and 2,048 spins no correlation in Fig. 1 changes by more than a fifth of the error bar.
- **Repulsion.** With $U=8t$ or $U=8.5t$ in the formula for the virtual hops, the theory agrees at 26 or 27 distances.
- **Bound.** With a constant that is smaller by 0.2% the numerical part of the proof fails.

All checks with their numbers are in [supplementary/checks.md](../supplementary/checks.md), and [supplementary/panels.md](../supplementary/panels.md) discusses the panels of the experiment one by one.

## Limits

- **Temperature.** Its error bar is large. At the upper end, $T=0.1t$, the theory with spins only agrees at 8 distances and the theory with virtual hops at 28, so their order does not change within the error bar. There the published simulation is no longer clearly better than the theory with virtual hops. Of the 26 common distances they agree at 17 and 18.
- **Error bars.** All distances come from the same images, so their errors are correlated. The number of distances within the error bars describes the agreement but is not a probability.
- **Repulsion.** The authors determined $U$ from the measured share of empty sites with their simulation. This share therefore tests our theories but not the simulation.
- **Edge.** Our calculations do not include an edge. An estimate from the published simulations shows that the numbers of distances in Table 1 depend strongly on it. With the edge of 12 × 12 sites, spins only can even agree at more distances than virtual hops. The correlation of nearest neighbours changes by at most a third of its error bar and distinguishes the two theories in every case. The atoms fill about 340 sites, more than the lattice of the simulation, and only the centre is measured, so the edge probably matters less in the experiment. The trap, the preparation and a difference of $0.75t$ between the potentials of the two sublattices are not included either. According to simulations of the authors, this difference has little effect on the spin correlations.
- **Not compared.** The structure factor and the map of all displacements contain the same correlations but have no error bars. They are discussed in the supplementary files. The experiment also has results for stronger repulsion and with fewer atoms, which are not treated here.
