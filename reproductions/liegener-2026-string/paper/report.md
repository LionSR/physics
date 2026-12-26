# Breaking an SU(2) string on one plaquette: the experiment and the theory without a cutoff

A comparison with K. Liegener, F. Kofler et al., *Observation of string breaking in a minimal 2+1D non-Abelian lattice gauge theory with dynamical matter on a fluxonium quantum computer*, [arXiv:2612.15713v1](https://arxiv.org/abs/2612.15713v1).

Sirui Lu. Draft 0.1.0, December 2026. The authors of the experiment were not involved.

**Summary.** Two static color charges are joined by a string of flux. The string breaks when a pair of fermions screens the charges. Liegener, Kofler et al. prepare the ground state of the smallest such model with gauge group SU(2) on six superconducting qubits, for many masses of the fermions and couplings $g$. Every link of their model has only two values of the flux, $j=0$ and $1/2$. We solve the same model with more values until nothing changes. With the cutoff of the experiment our calculation gives the published exact curves, and the measured points follow them. Without the cutoff, at the coupling $g=1.14$ that the paper uses to tell SU(2) from the group Z$_2$, the string breaks at the mass 0.075 instead of 0.369. The paper's criterion for SU(2) is that the magnetic energy shrinks when the string forms, while it grows in the corresponding Z$_2$ model for any couplings. At this coupling it shrinks by 45% with the cutoff and by 3% without it. Above $g=1.21$ it grows for SU(2) too. Another quantity takes over. Just above the level crossing the density of particles is 0.54 in the full theory, 0.11 with the cutoff, and exactly zero in the Z$_2$ model for any couplings.

## The experiment

The model has two sites, joined by two links that form one plaquette. Each site has a static charge of spin 1/2 and holds up to two fermions. A fermion pair costs the energy $2m$. The electric energy of a link is $g^2j(j+1)/2$, and the magnetic energy is $H_B=-(2/g^2)\thinspace\mathrm{tr}\thinspace U$ with the product $U$ of the two link matrices. At a large mass a string of flux joins the charges along one link or the other. At a small mass a quark and an antiquark screen the charges, and the density of particles $\rho$ is close to one.

The allowed fluxes $j=0$ and $1/2$ are also those of a Z$_2$ theory. The paper therefore asks how one can see that the simulated theory is SU(2), and it looks for "a criterion to verify that genuinely non-Abelian physics has been simulated". Its answer is the magnetic energy. When the string replaces the pair at growing mass, the size of this energy falls in the SU(2) model. In a Z$_2$ model it always grows, for any couplings. The measured size falls, already before error mitigation. The paper says that with the cutoff, and within the accuracy of the experiment, the density of particles is not enough to tell the two theories apart.

The authors name the limits of the cutoff. They call the model a toy model at low $g$, where its transition "must not be interpreted as a prediction of full SU(2) Yang–Mills theory", because the limit $g\to0$ needs a much larger cutoff. They also explain that the cutoff removes the flux $j=1$ and thereby halves the amplitude with which the plaquette moves the string. They do not give results for a larger cutoff.

## Results

### With the cutoff of the experiment, our model is theirs

The exact curves in Figs. 2b, 2d and 4 of the paper agree with our calculation within 0.0001. The string breaks at the masses 0.369 and 0.882 for the two couplings of these figures, as in the paper. Table 1 compares the points after all steps of error mitigation with both theories. The model with the cutoff describes them, with one systematic deviation that the paper also reports: the magnetic energy of the broken string is too small in size, by 2.2 to 3.3 error bars at the three points. At the transition the measured size falls by 42% between neighbouring points.

**Table 1. Measured points and both theories.** "Within" counts the points that lie within their error bar of the theory. "Deviation" is the mean absolute deviation. The full theory is not the model that the experiment prepares, so its deviations are the effect of the cutoff and no failure of the device.

| Panel of the paper | Points | Within, $j\leq1/2$ | Deviation | Within, full SU(2) | Deviation |
|---|---:|---:|---:|---:|---:|
| 2b, $\rho$, $g=1.14$ | 10 | 6 | 0.027 | 6 | 0.232 |
| 2d, $\rho$, $g=0.737$ | 8 | 8 | 0.016 | 5 | 0.356 |
| 4a, $p_{\mathrm{mes}}$, $g=1.14$ | 10 | 8 | 0.015 | 7 | 0.258 |
| 4b, $p_{\mathrm{bar}}$, $g=1.14$ | 10 | 9 | 0.011 | 8 | 0.023 |
| 4c, $\langle H_B\rangle$, $g=1.14$ | 10 | 7 | 0.037 | 0 | 1.063 |

### Without the cutoff the string breaks much earlier

![Density of particles and magnetic energy against the mass at the coupling 1.14, for four limits of the flux and from the experiment](fig1.png)

**Figure 1. The ground state at $g=1.14$.** Left: density of particles. Right: magnetic energy. Circles: experiment after all three steps of error mitigation. Dashed gray: calculation with $j\leq1/2$, the model of the experiment. Blue: $j\leq1$ and $j\leq3/2$. Orange: $j\leq6$, which stands for the full group.

Two masses describe the transition. At the first, the lowest levels of two symmetry sectors cross and the ground state jumps. At the second, the density of particles is 1/2, which is the paper's definition of the breaking of the string. With the cutoff both are 0.369 at $g=1.14$. In the full theory the levels cross at 0.066, where the density jumps from 0.98 to 0.54. It then falls smoothly and passes 1/2 at 0.075.

All ten measured masses are larger than both, from 0.1 upwards. In the full theory the string is therefore broken at none of them, while the experiment finds a broken string at three. At the smallest measured mass, 0.1, the density of the full theory is still 0.40. At large mass the magnetic energy is −2.05 in the full theory and −0.77 with the cutoff.

At strong coupling the cutoff matters less. The mass at which the string breaks is 14% too large at $g=1.76$ and 5% too large at $g=2$.

### The sign of the change in magnetic energy depends on the cutoff

![Mass at the level crossing and relative change of the magnetic energy there against the coupling, for four limits of the flux](fig2.png)

**Figure 2. The level crossing.** Left: mass at which the lowest levels of the two symmetry sectors cross. Right: relative change of the size of the magnetic energy at the crossing, towards larger mass. The dotted line marks the coupling of Fig. 1. The orange line starts at the first calculated coupling with a crossing at positive mass, $g=1.04$.

At $g=1.14$ the size of the magnetic energy falls by 45% at the crossing in the model of the experiment. It falls by 10% with $j\leq1$ and by 3% in the full theory. Towards larger masses it then grows, and far from the crossing it is 12% larger than on the side of the broken string.

- **Above $g=1.21$ the sign is reversed.** The size of the magnetic energy grows, as in a Z$_2$ theory. With $j\leq1/2$ this happens above $g=1.38$. The paper gives its argument for $g\lesssim1.35$, which agrees.
- **From $g=0.5$ to 1.02 there is no level crossing at positive mass.** The string still breaks when the mass decreases, but the density changes smoothly, without a jump. With $j\leq1/2$ the crossing exists at all these couplings.

The mechanism is the one that the paper describes. A loop of flux that is added to a string of spin 1/2 gives $j=0$ with weight 1/4 and $j=1$ with weight 3/4. With $j\leq1/2$ the second part is missing, so the string gains less magnetic energy than the empty links of the broken string. When $j=1$ is allowed, most of this disadvantage disappears.

### Without the cutoff, the density tells the theories apart

A weak or reversed change of the magnetic energy does not make the two theories equal. Table 2 compares SU(2) with the Z$_2$ model of the paper. As in the paper, three factors in the Z$_2$ model are adjusted, so that it has the same level crossing and the same hopping and magnetic energy at half the mass of the crossing.

**Table 2. Both sides of the level crossing.** Change: relative change of the size of the magnetic energy. $\rho$: density of particles just above the crossing.

| $g$ | Limit | Crossing | Change, SU(2) | Change, Z$_2$ | $\rho$, SU(2) | $\rho$, Z$_2$ |
|---|---|---:|---:|---:|---:|---:|
| 1.10 | $j\leq1/2$ | 0.386 | −47.4% | +47.5% | 0.10 | 0 |
| 1.10 | full | 0.049 | −4.0% | +19.5% | 0.62 | 0 |
| 1.14 | $j\leq1/2$ | 0.369 | −45.4% | +52.3% | 0.11 | 0 |
| 1.14 | full | 0.066 | −3.1% | +24.9% | 0.54 | 0 |
| 1.20 | $j\leq1/2$ | 0.352 | −40.4% | +64.1% | 0.12 | 0 |
| 1.20 | full | 0.097 | −0.4% | +36.5% | 0.44 | 0 |
| 1.30 | $j\leq1/2$ | 0.354 | −25.1% | +98.2% | 0.12 | 0 |
| 1.30 | full | 0.157 | +9.7% | +66.1% | 0.32 | 0 |

The magnetic energies still differ, but the rise in the Z$_2$ model depends on how its couplings are adjusted. The density does not. In every Z$_2$ model the hopping cannot act on the symmetric string, as the paper shows, so there are no particles at all above the crossing. In SU(2) the hopping also acts on the symmetric string, with the weight 3/8 that the paper derives and calls the origin of the difference. With the cutoff this gives a density of only 0.11, and the nearest measured value, 0.09 with an error of 0.06, cannot be told from zero. The density of mesons in Fig. 4a of the paper must vanish in the Z$_2$ model too. Its first two points above the crossing are 2.1 and 2.6 error bars above zero, which is a hint at most. In the full theory the density of particles is 0.54 at $g=1.14$.

A density alone is not enough, because below its crossing a Z$_2$ model can have almost any density. The state must also be known to be even under the reflection that exchanges the links. A density that is clearly not zero in the even ground state would exclude every Z$_2$ model of this kind with positive couplings.

## What this means

The device was asked to prepare the ground state of the model with $j\leq1/2$, and most data agree with it. At its coupling this model differs from every Z$_2$ model, as the paper says. But a magnetic energy that shrinks is no general property of SU(2). At the coupling of the experiment most of the fall is an effect of the cutoff. At most other couplings from $g=0.5$ upwards the energy grows, or there is no level crossing. An experiment with more flux per link should measure the density of particles together with the reflection parity, just above the level crossing. There must be a crossing, so the coupling must be above 1.02. It should not be much larger, because the density falls from 0.62 at $g=1.10$ to 0.32 at $g=1.30$.

## Methods

**Model.** The Hamiltonian is Eq. (1) of the paper on the graph of its Fig. 1b, with the same electric energy on both links and two fermions in total:

$$H=\frac12\sum_{a}\left(\psi^\dagger_{0a}(U_u)_{ab}\psi_{1b}-\psi^\dagger_{1a}(U_d)_{ab}\psi_{0b}+\mathrm{h.c.}\right)+m(N_0-N_1)+\frac{g^2}{2}(E_u^2+E_d^2)-\frac{2}{g^2}\mathrm{tr}\thinspace U_uU_d$$

A sum over $b$ is implied. The phases of the paper are absorbed in the fermions of site 1, and the relative sign of the two hopping terms remains.

**Solution.** A gauge transformation sets $U_d=1$. Then all charges sit in one place and form a singlet, and $E_d$ is the sum of the charges of site 1 and of the right end of the other link. We build the matrices in the basis $|j,m,n\rangle$ of one link and diagonalize them. The limit on $j$ holds for both links. There are 9 states with $j\leq1/2$, as in the paper, and 119 with $j\leq6$.

**Transition.** The reflection that exchanges the links divides the states into two sectors. The broken string is odd, and the symmetric intact string is even. The level crossing is the mass at which the lowest levels of both sectors cross. The mass with $\rho=1/2$ differs from it at the calculated couplings from $g=1.04$ to 1.16 in the full theory, and at strong coupling.

**Z$_2$ model.** We use the six states and the Hamiltonian in the appendix of the paper. With $j\leq1/2$ and $g=1.14$ the magnetic energy goes from −1.32 to −2.00, as the red line in its Fig. 4c.

**Coupling.** The ten couplings of the paper are evenly spaced on a logarithmic scale from 0.2 to 10. We infer that its 1.14 stands for 1.138 and its 0.737 for 0.7368. With these values the critical masses round to the published ones.

**Measured points.** We found no released data. The points come from the vector graphics in the source of the paper. The exact curves in the same panels show that the reading error is below 0.0001. This comparison leaves out masses within 1% of the level crossing, where the curves jump. We did not use the energies in Figs. 2a and 2c or the colours in Fig. 3.

## Checks and limits

- **Size of the largest spin.** With $j\leq4$ and $j\leq6$ the level crossing at $g=1.14$ is the same to six digits. At $g=0.5$ the mass with $\rho=1/2$ still changes by 0.0001. Below $g=0.5$ we make no statement, because $j\leq4$ gives a crossing there that $j\leq6$ removes.
- **Independent limits.** Without hopping, the energy of the broken string agrees with that of a chain of flux loops to 12 digits. The generators of the links obey their commutation relations with $U$, and $UU^\dagger=1$ holds away from the cutoff.
- **The smallest model only.** The paper freezes two of the four sites and counts the electric energy of the lower three links once. We keep both choices. If the lower path had the electric energy of three links, the reflection would be no symmetry and the crossing would be avoided, as the paper notes. The numbers here do not apply to larger lattices.
- **The density as a criterion** was tested in this model only, at four couplings. It uses that the hopping cancels on the symmetric string, which needs the reflection.
