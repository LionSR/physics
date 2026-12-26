# Holes in coupled Hubbard chains: four calculations and one experiment

A comparison with D. Bourgund et al., *Formation of individual stripes in a mixed-dimensional cold-atom Fermi–Hubbard system*, [Nature **637**, 57 (2025)](https://doi.org/10.1038/s41586-024-08270-7), [arXiv:2312.14156v1](https://arxiv.org/abs/2312.14156v1).

Sirui Lu. Draft 0.1.0, December 2026. The authors of the experiment were not involved. The results of the tensor network are preliminary.

**Summary.** In a magnet made of cold atoms, missing atoms (holes) can attract each other, because two neighbouring holes disturb the magnetic order less than two separate ones. Bourgund et al. made this attraction visible with atoms that hop only along parallel chains, while the spins still couple between the chains. At larger distances across the chains they found signs of lines of holes, called stripes. We compare the experiment with the simulation that was published with it and with three new calculations. The comparison depends on what an empty site in an image stands for. Some atoms are lost when the image is taken, and every site that holds two atoms leaves another site empty. These additional empty sites weaken the correlations of the holes in the images. Their places are not known, but the published mean density limits how many of them can sit next to sites with two atoms. Within this limit the published simulation comes close to the measured attraction between neighbouring chains. Two and three chains apart, the experiment shows more than the coupling of the spins gives in our calculations, by about two and three times the statistical error if the additional empty sites are at random places. The authors already point out that their simulation does not reproduce the correlation two chains apart. Atoms can still hop over two chains. In our calculations for thermal equilibrium this pushes the holes apart and makes the difference two chains apart larger. The existing images can show where the additional empty sites are, and they can also test the hopping over two chains.

## The experiment

In the Hubbard model, atoms hop between neighbouring sites of a lattice, and two atoms on the same site repel each other. With one atom per site and a strong repulsion, neighbouring spins prefer to be antiparallel. A hole interrupts this order. Two holes side by side interrupt it less than two separate ones, so the magnetic order can bind them. In an ordinary square lattice the motion of the holes works against this at the temperatures of present experiments, because holes are fermions and avoid each other.

Bourgund et al. therefore allowed the motion in one direction only (Fig. 1a). They raised the potential of every second chain of a square lattice by $\Delta$, about two thirds of the repulsion $U$ between two atoms on the same site. An atom then cannot hop to a neighbouring chain, because the energies do not match. The spins still couple between the chains. This coupling, the exchange, needs only virtual hops, in which an atom visits the occupied site next to it for a very short time. Pairs of holes were seen before in ladders of two such chains ([Hirthe et al., 2022](https://arxiv.org/abs/2203.10027)). For many chains, theory expects stripes at temperatures that experiments can reach ([Schlömer et al., 2022](https://arxiv.org/abs/2208.07366)).

An image shows which of about 110 sites are empty. As in the article, doping means the share of these empty sites. The correlation $g(\mathbf d)-1$ compares how often two empty sites are found at the distance $\mathbf d$ with the result for independent ones. A positive value means that the holes attract each other. The authors found positive values between neighbouring chains, and at dopings of 17% and more also two and three chains apart. They read the latter as a sign of extended stripes.

The authors compare the data with their simulation of a smaller lattice. They write that its trend is qualitatively comparable with the data between neighbouring chains and on the diagonal, but not two chains apart. They attribute the differences to the small lattice and to the model of the simulation, in which no site can hold two atoms. As further possible reasons they name a weak hopping over two chains, which the simulation leaves out, and the distribution of the holes over the chains. We ask which of these reasons matter, and compare four calculations:

1. **Published simulation.** The t-J model on three chains of eight sites, with the same number of holes in every chain. The spins couple between the chains, and there is no hopping across the chains.
2. **Exchange only.** The same kind of coupling between the chains on 12 × 12 sites, where the number of holes in a chain can vary. We use a tensor network, which describes the thermal state by one small tensor for every site. Images can be drawn from it as in the experiment. The temperatures are $T=0.40t_x$ and $0.33t_x$, where $t_x$ is the energy of hopping along the chains. The authors determined $0.3(1)t_x$ and $0.4(1)t_x$ from the spins along and across the chains.
3. **Exchange and hopping.** The same tensor network with the hopping over two chains.
4. **Preparation.** The evolution in time while the atoms are prepared, on lattices of up to 16 sites.

![Three drawings. First: five horizontal chains of eight atoms with alternating spins. Every second chain is marked as higher. Three holes in neighbouring chains form a vertical line, and two more holes sit elsewhere. An arrow along a chain is marked t x and a bond between two chains J y. Second: an atom on a higher site moves over a lower site, which holds an atom with the opposite spin, to an empty higher site. The level of the doubly occupied site is only slightly above the start. Below it says 93 Hz. Third: the same for two lower chains with a higher site in between. The level of the doubly occupied site is far above the start. Below it says 5 Hz.](fig1.png)

**Figure 1. Chains with alternating potential.** **a**, Top view of a part of the lattice. Arrows show the spins, and empty circles are holes. Atoms hop along the chains with the energy $t_x$, and the spins of neighbouring chains couple with $J_y$. Every second chain has a higher potential. Three of the holes form a line across the chains. **b**, **c**, Hopping over two chains if an atom with the opposite spin sits in between. The heights are energies, drawn to scale. The dashed line is the energy of a second atom on the middle site. The moving atom has to pass this level, which lies much higher between two lower chains. The numbers give the strength of the hopping if the two atoms form a singlet. A second way, in which the atom in the middle moves first, is not drawn. It adds to the first one in **b** and nearly cancels it in **c**.

## Results

### Not every empty site is a hole

An atom can be lost while the image is taken, which happens to 4.2% of the atoms in this apparatus. The lost atoms are at random places and therefore weaken every correlation in the image. In addition, 2.3(4)% of the sites hold two atoms. Each of these doubly occupied sites leaves another site empty, and where these empty sites are has not been published. They can be at random places, like the lost atoms. They can behave like the holes, if they move as freely. Or they can sit next to the doubly occupied sites. The image has then caught atoms on the virtual hops that cause the exchange.

The published mean density limits the last possibility. A virtual hop across the chains nearly always moves an atom from a higher to a lower chain. If the images showed all of these hops, a lower chain would hold 0.06 to 0.08 more atoms per site than a higher one. The published map of the density shows a difference of only 0.030(4) between neighbouring chains. At most about half of the hops can therefore be visible, unless something else moves atoms into the higher chains.

We compare three cases for the empty sites that belong to doubly occupied sites. They are at random places, they behave like the holes, or half of the virtual hops are visible and the other empty sites are at random places. The published data do not decide between them ([details](../supplementary/details.md)). The measured repulsion of holes in the same chain is closest to the calculation with random places, which we use unless stated otherwise. About 30% of the empty sites are then not holes, and about 40% of every correlation is left.

![Three graphs of the correlation of the holes. Across the chains the measured values are positive up to a distance of five sites. The model with the exchange only meets the first two values and is close to zero beyond the first one. The model with the hopping is lower at the first distance and negative at the second one. The published simulation, evaluated like the experiment, lies on the curve with the exchange only. Along the chains the measured values and both models are strongly negative at the first distance and approach zero at a distance of four sites. The third graph shows the mean over distances from two to six chains against the displacement along the chains. The measured mean is about 0.02 without a displacement, about 0.01 for one to three sites and close to zero beyond. Both models are close to zero everywhere.](fig2.png)

**Figure 2. Correlation of the holes at a doping of 18%.** **a**, Holes in different chains at the same position along the chains, against the distance. **b**, Holes in the same chain, against the distance. **c**, Mean over all distances from two to six chains, for holes that are displaced along the chains. Without a displacement its error follows from the published ones, and otherwise from the scatter of the values. Circles: experiment. Lines: tensor network at $T=0.40t_x$, evaluated like the images, with the additional empty sites at random places. The shaded areas reach to the result at $T=0.33t_x$. The sampling errors, at most 0.006, are not shown. Triangles: published simulation, evaluated like the experiment (Table 1).

### Between neighbouring chains the published simulation comes close to the experiment

The published simulation seems to give an attraction more than four times as strong as the measured one. Two steps remove most of this difference (Table 1). The first one concerns the density. A stripe with a fixed position appears in the mean density, and dividing by the densities of the two sites would hide it. The authors therefore divide by the square of the mean density. But holes in a short chain are found near its middle in any case, because they avoid the ends. Free holes on separate chains, calculated without any adjusted parameter, reproduce the published density and also the whole published correlation two chains apart. We therefore divide by the densities of the two sites. The second step adds the additional empty sites at random places. Between neighbouring chains the simulation then lies above the measured value by 1.4 times the error, and on the diagonal it agrees.

**Table 1. The published simulation, evaluated like the experiment.** Correlation of the holes for one hole in every chain of eight sites at $T=0.41t_x$. Published: divided by the square of the mean density. Local densities: divided by the densities of the two sites. In the image: with the additional empty sites at random places. Images with this mean number of holes have a doping of 18.0%. The measured value is interpolated between the two nearest dopings. Brackets: standard error of the last digits.

| Distance | Published | Local densities | In the image | Measured |
|---|---:|---:|---:|---:|
| Neighbouring chains | +0.310 | +0.187 | +0.084 | +0.069(10) |
| On the diagonal | +0.245 | +0.057 | +0.026 | +0.023(6) |
| Two chains apart | +0.107 | +0.003 | +0.001 | +0.027(10) |

The other two cases shift the simulation, but it stays close to the experiment. If the empty sites of the doubly occupied sites behave like the holes, it lies 1.7 times the error above the measured value, and if half of the virtual hops are visible, 1.7 times the error below.

The tensor network with the exchange only gives nearly the same values as the published simulation (Fig. 2a). With the hopping over two chains the attraction between neighbouring chains is weaker and lies on average below the data (Table 2). This does not decide between the two models. The coupling $J_y=0.6(2)t_x$ of the spins between the chains is known only to a third, and a change by one error changes the attraction by about 40% ([details](../supplementary/details.md)).

![Four graphs of the correlation of the holes against the doping. Between neighbouring chains and on the diagonal the measured values fall with the doping, and so do both models. Between neighbouring chains most points lie between the two models. Two and three chains apart the points at dopings from 17 to 25 percent are positive and lie above both models. Two chains apart the model with the hopping is negative.](fig3.png)

**Figure 3. Correlation of holes in different chains against the doping.** **a**, Neighbouring chains. **b**, Neighbouring chains and neighbouring sites along the chains. **c**, Two chains apart. **d**, Three chains apart. Symbols, lines and shaded areas as in Fig. 2. The models end at the lowest density of holes that was calculated.

### Farther apart the experiment shows more than the exchange gives

Two and three chains apart, the calculations with the exchange only give almost no correlation (Fig. 3c and d). The experiment shows a positive one at dopings of 17% and more. On average over the six dopings of Table 2 it exceeds these calculations by about twice the error two chains apart and three times the error three chains apart. These errors contain only the statistics. The limited bond dimension of the tensor network, which sets its accuracy, adds an uncertainty that is nearly as large. With it the excess is about 1.5 and 2.5 times the error. In the other two cases of Table 2 the excess is one to three times its statistical error two chains apart, and two to three times three chains apart.

In our calculations, none of the reasons named by the authors explains this excess. The tensor network has a larger lattice and varying numbers of holes in the chains, and it still gives almost no correlation. What the t-J model leaves out is mainly the hopping over two chains. It makes the difference larger, as the next section shows. Colder atoms would hardly explain the excess either, because the attraction between neighbouring chains would then be too strong.

The excess has a direction (Fig. 2c). Averaged over the distances from two to six chains, the measured correlation is largest for holes at the same position along the chains, and close to zero on average for displacements of three to six sites. The difference is about twice its error. The holes thus seem to prefer similar positions along the chains, as in a stripe, and this is how the authors interpret their data.

Two chains apart there is another possible origin. Two atoms of two higher chains can move together onto an empty site between them. This leaves two empty sites exactly two chains apart and two atoms on the site in the middle. The authors chose the potential slightly above $U/2$ to avoid this process. One such event in about 20 images would be enough to explain the whole excess over the exchange at this distance. It cannot explain the excess three chains apart.

### The hopping over two chains should push the holes apart

The potential does not stop all motion across the chains. The chain beyond the neighbouring one has the same potential, and an atom can reach it through the site in between. The authors observed this hopping with single atoms. They point out that it could keep holes away from each other at this distance, but expect the effect to be small. They also note that their estimate of its strength neglects an atom on the site in between.

In most cases there is such an atom, and it changes the result (Fig. 1b and c). The moving atom can then pass through a doubly occupied site. If the two atoms form a singlet, the state that the exchange favours, the hopping between two higher chains is about four times as strong as the estimate, and as strong as the coupling of the spins. Between two lower chains it then almost vanishes. In the calculated states slightly more than half of these pairs of atoms form a singlet. For the others the estimate of the authors holds.

An atom and a hole two chains apart can thus change places, which lowers their energy. Two holes cannot. In the calculation the holes of two higher chains therefore avoid each other, while those of two lower chains do not (Fig. 4a). On average over all chains the correlation at this distance becomes negative, and the difference to the experiment grows to more than six times its statistical error (Table 2).

The disagreement remains in the other two cases. With half of the virtual hops visible, the difference two chains apart is smaller, because the middle step of the hopping then looks like two empty sites at this distance. But it is still more than four times its error, and the calculated attraction between neighbouring chains is only about a quarter of the measured one.

**Table 2. The tensor network against the experiment, for three places of the empty sites that belong to doubly occupied sites.** Mean difference, prediction minus measurement, at a fixed distance over the six dopings from 15.6% to 24.8%, for $T=0.40t_x$. The lost atoms are at random places in all three cases. In the third case half of the virtual hops across the chains are visible, about the most that the mean density allows. The last column is the calculated correlation of two neighbours in the same chain at a doping of 18%, where the experiment found −0.255(11). Brackets: statistical errors of the last digits. They contain neither the effect of the bond dimension, about 0.005, nor the uncertainty of the third case. The small lattices behind it differ between neighbouring chains by up to 0.006. The results for $T=0.33t_x$ are in the [details](../supplementary/details.md) and the [checks](../supplementary/checks.md).

| Places | Model | Neighbouring chains | On the diagonal | Two chains apart | Three chains apart | In the same chain |
|---|---|---:|---:|---:|---:|---:|
| At random | Exchange only | +0.013(6) | +0.015(4) | −0.014(6) | −0.023(7) | −0.307 |
| At random | Exchange and hopping | −0.019(6) | +0.006(4) | −0.041(6) | −0.020(7) | −0.288 |
| Like the holes | Exchange only | +0.037(7) | +0.022(5) | −0.009(6) | −0.022(7) | −0.435 |
| Like the holes | Exchange and hopping | −0.002(6) | +0.010(5) | −0.047(6) | −0.016(7) | −0.405 |
| Half of the virtual hops visible | Exchange only | −0.013(6) | +0.013(4) | −0.017(6) | −0.023(7) | −0.347 |
| Half of the virtual hops visible | Exchange and hopping | −0.049(6) | +0.003(4) | −0.029(6) | −0.020(7) | −0.327 |

![Two graphs. Left: the calculated correlation two chains apart is about minus 0.05 for two higher chains and close to zero for two lower chains. The measured values for all pairs lie above both at dopings of 17 percent and more. Right: during the last ten milliseconds of the ramp the attraction between neighbouring chains grows to its full thermal value, while the repulsion between two higher chains reaches about half of it. Within two to five milliseconds after the ramp the repulsion grows to about 80 percent.](fig4.png)

**Figure 4. Two higher and two lower chains.** **a**, Calculated correlation two chains apart for the two kinds of pairs, with the exchange and the hopping. Lines and shaded areas as in Fig. 2. The experiment gives the mean over both kinds. **b**, Simulated part of the thermal correlation during the preparation and while the atoms are held afterwards. In the experiment the images are taken after the ramp, and no holding time is given. Lines: mean over three lattices with 12 to 16 sites and two temperatures. Areas: range of these results and, for the repulsion, of two ways to count it ([details](../supplementary/details.md)).

### Neither the preparation nor a weaker coupling removes the difference

So far we have assumed thermal equilibrium. In the experiment the atoms are first loaded into separate chains, and then the chains are coupled. Most of the coupling appears at the end of this ramp. Over the whole ramp it has the effect of only 4 ms with the final coupling. In the simulation, the attraction between neighbouring chains forms completely in this time, but only about half of the repulsion between higher chains (Fig. 4b). Afterwards the lattice is frozen for the image, and during this step the correlations shrink further. On average 78% of the attraction and 38% of the repulsion of the thermal state are left. The difference to the experiment two chains apart then becomes a third smaller. It is still four to five times its statistical error.

In the simulation this freezing also ends most of the virtual hops. If the lattice froze so fast that half of them are still visible, the correlations are close to those at the end of the ramp. About three to four times the error is then left, and the calculated attraction between neighbouring chains is only about a quarter of the measured one ([details](../supplementary/details.md)).

A weaker coupling between the spins would also reduce the repulsion two chains apart. However, the attraction between neighbouring chains would then be too weak. Even without any repulsion the measured correlation two chains apart exceeds the calculated one, by about three times its error ([details](../supplementary/details.md)).

### Three tests

**Doubly occupied sites.** The images show which sites hold two atoms. The existing data can therefore tell how often an empty site lies next to such a site, and how often two empty sites lie on both sides of one across the chains. This would replace our assumption about the additional empty sites by a measurement. It would also reveal the process that creates pairs of empty sites two chains apart.

**Higher and lower chains.** In the calculation only the higher chains repel each other. If it is known for every image which chains are the higher ones, the existing data can be divided into the two kinds of pairs. With the published number of images this difference could be recognized in equilibrium. If only the part exists that is left after the ramp and the freezing, it could hardly be recognized. Doubly occupied sites need not affect both kinds of pairs in the same way, so the first test should come before this one.

**Holding time.** If the atoms are held for about 5 ms after the ramp, the repulsion between higher chains should grow to about 80% of its thermal value or more, and the attraction between neighbouring chains should stay the same. If the correlation two chains apart then remains positive, the short preparation is not the reason, and the model lacks something that lines up the holes.

## Methods

This section names the main steps. The complete description is in [supplementary/details.md](../supplementary/details.md).

**Model.** The atoms are described by the Hubbard Hamiltonian

$$
H=-\sum_{\langle ij\rangle\sigma}t_{ij}\left(c_{i\sigma}^\dagger c_{j\sigma}+c_{j\sigma}^\dagger c_{i\sigma}\right)+U\sum_i n_{i\uparrow}n_{i\downarrow}+\Delta\sum_{i\in\mathrm{higher}}\left(n_{i\uparrow}+n_{i\downarrow}\right)
$$

with $t_{ij}=t_x$ along and $t_y$ across the chains. The authors determined $t_x=163(10)$ Hz, $t_y=253(13)$ Hz, $U=4.4(1)$ kHz and $\Delta=0.65(5)U$, all divided by Planck's constant. In second order the spins of neighbouring chains then couple with $J_y=2t_y^2[1/(U-\Delta)+1/(U+\Delta)]=0.6(2)t_x$. We use $U=27t_x$ and $\Delta=0.65U$. In the calculations an exchange of the spins and, in the model with the hopping, a hopping over two chains take the place of $t_y$. The strengths of both terms in this model come from an exact solution for three sites across the chains.

**Correlation.** Distances are pairs of numbers, first along the chains and then across them. With $h_i=1$ for an empty site and $h_i=0$ otherwise, we use

$$
g(\mathbf d)-1=\frac{\sum_i\langle h_ih_{i+\mathbf d}\rangle}{\sum_i\langle h_i\rangle\langle h_{i+\mathbf d}\rangle}-1-o,\qquad o=\frac{\mathrm{Var}(N)-\langle N\rangle(1-n)}{\langle N\rangle^2},
$$

where $N$ is the number and $n$ the density of the empty sites. The offset $o$, introduced by the authors, removes the correlation that a nearly fixed number of empty sites causes at all distances. The measured correlations are the source data of the article. The mean density comes from a map in the dissertation of D. Bourgund ([LMU München, 2024](https://doi.org/10.5282/edoc.33912)), which the article shows as Extended Data Fig. 1b.

**Images.** We calculate what an image would show. The probability of 4.2% that an atom is missing comes from an earlier experiment on the same apparatus with the same detection ([Hirthe et al., 2022](https://arxiv.org/abs/2203.10027)). The share of doubly occupied sites is the published 2.3(4)%. The number of holes varies from image to image, and the images are sorted by their number of empty sites. We take both into account for the tensor network. For the published simulation we use the images whose mean number of holes is that of the simulation.

**Tensor network.** The thermal state is a projected entangled pair state with bond dimension $D=16$ on 12 × 12 sites with an edge. It is cooled from infinite temperature by an evolution in imaginary time, and Monte Carlo sampling then gives the images. For each model and temperature we calculated six densities and interpolate between them. The states were calculated with the fermionic tensor networks of [netketx](https://github.com/LionSR/FeedforwardTNS), a library for variational Monte Carlo. This part of the library is not released yet, so the states cannot be recalculated from this folder. The samples are included.

**Preparation.** We solve the time evolution of the model without doubly occupied sites on open lattices of up to 4 × 4 sites, with couplings from the published depths of the lattice. We compare with the thermal state that has the same energy and the same conserved numbers of atoms. The effect of the freezing comes from the complete Hubbard model on 3 × 3 sites.

**Errors.** The errors of the experiment are the published ones, and no systematic error is known for them. A mean over several dopings takes into account that neighbouring dopings have images in common. If we count a difference in units of its error, we mean the statistical error of the experiment and of the sampling. The effect of the bond dimension is not included.

## Checks

- **Tensor network.** On 4 × 4 sites its correlations across the chains, as means over four states, differ from an exact solution by at most 0.015. On 12 × 12 sites, two states of the model with the hopping were also calculated with $D=24$. Single correlations change by 0.016 (root mean square), about twice the sampling error, in both directions. In the images this shrinks to about 0.005. These states have about 23% holes, more than the 11% to 17% that belong to the dopings of Table 2. At 11% to 14% holes $D=24$ was tested on 4 × 4 sites alone. The model with the exchange only, on which the excess two and three chains apart rests, was also tested with $D=24$ on 4 × 4 sites alone.
- **Hamiltonian without doubly occupied sites.** On 3 × 3 sites it agrees with the complete Hubbard model to about 0.01 across the chains.
- **Other choices.** Lower dopings, a smaller region of the average, another share of doubly occupied sites and a slower ramp do not change the conclusions.

More checks are in the [details](../supplementary/details.md), and their numbers in [supplementary/checks.md](../supplementary/checks.md).

## Limits

- **Additional empty sites.** The share of lost atoms comes from another experiment, and the places of the empty sites that belong to doubly occupied ones are not known. The limit for them assumes that the same chains are the higher ones in all images, that the published density counts both atoms of a doubly occupied site, and that nothing else moves atoms into the higher chains. We also assume that the atoms are lost independently of each other. If atoms at the same position in neighbouring chains were lost together, this would look like a line of holes.
- **Size of the excess.** Two and three chains apart, the excess over the calculations with the exchange only is at most about three times its statistical error, and about 2.5 times the error that contains the effect of the bond dimension. Both values come from the same images and must not be combined as if they were independent.
- **Tensor network.** The results are preliminary, and most of them have $D=16$. The effect of the bond dimension is known only from a few states, which have more holes or fewer sites. The states come from cooling, whose errors at the lower temperature we know only from 4 × 4 sites.
- **Preparation.** The lattices in the simulation have at most 16 sites. We apply the parts from the small lattices to the tensor network, which assumes that they do not depend on the size. The single results differ by more than a factor of two.
- **Couplings.** $J_y$ is known to a third, and the temperature to a quarter or a third. A higher temperature and a weaker coupling have similar effects between neighbouring chains, so the comparison there does not fix either of them.
- **Data that we do not compare.** The article also counts connected lines of holes and correlations of three and four holes. These depend on how lost atoms and doubly occupied sites are counted, and we do not use them.
- **Other calculations.** We searched for later calculations of the hole correlations in this experiment and know of none.
