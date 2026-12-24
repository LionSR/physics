# Symmetry, change of sign and Ising magnet

This file contains the arguments behind the interpretation in `paper/report.md`. `code/figure-reproduction/ising_magnet.py` prints the numbers of the sections on the Ising magnet and on the size of the lattice, and `checks.py` in the same folder those of the others. Energies and temperatures are in units of $t$ where no unit is given.

## Fixed spin axis and average

In every Slater determinant of the mixture the spins point up or down along one axis. Let $C^\parallel_{\mathbf d}$ be the correlation of the spin components along this axis, and $C^\perp_{\mathbf d}$ that of a component perpendicular to it. If the experiment measures a component at an angle $\vartheta$ to the axis, the mixture predicts

$$
C_{\mathbf d}(\vartheta)=\cos^2\vartheta\thickspace C^\parallel_{\mathbf d}+\sin^2\vartheta\thickspace C^\perp_{\mathbf d}.
$$

The average over all directions of the axis is

$$
\overline{C}_{\mathbf d}=\frac{C^\parallel_{\mathbf d}+2C^\perp_{\mathbf d}}{3}=\frac43\langle\mathbf S_i\cdot\mathbf S_{i+\mathbf d}\rangle .
$$

A common rotation of all spins turns a Slater determinant into another Slater determinant. The averaged mixture is therefore again a mixture of Gaussian states with positive weights. The mean spin vanishes, because a distribution of the atoms and the one with all spins reversed have the same weight.

The Hamiltonian commutes with the total spin, and the experiment uses the same number of atoms in both spin states. In thermal equilibrium the two parts are then equal. In the mixture they are not. For axial neighbours the perpendicular part lies between $-0.017$ and $-0.012$, whereas the part along the axis lies between $-0.40$ and $-0.14$. For diagonal neighbours it reaches $-0.011$ at $t'/t=0.97$, and for all other displacements it stays below $0.001$. A perpendicular correlation needs atoms of both spin states that are spread over the two sites, so it is appreciable only for pairs that are joined by a hopping.

## Two spins

Two spins with the exchange energy $J\thinspace\mathbf S_1\cdot\mathbf S_2$ show the difference between the thermal state and the mixture in its simplest form. The table lists $4\langle S^a_1S^a_2\rangle$ for a direction $a$.

| State | Along the axis | Perpendicular to it | Average over all directions |
|---|---|---|---|
| Singlet | −1 | −1 | −1 |
| One spin up and one down | −1 | 0 | −1/3 |

At high temperature the thermal state has the correlation $-J/4T$ in every direction, to first order in $J/T$. The mixture with a fixed axis has the same value along its axis and zero perpendicular to it, and the averaged mixture has a third of it. Along its axis the mixture with a fixed axis is thus right at high temperature, and it fails when the spins begin to order. The averaged mixture is too weak from the beginning. In the experiment $J/T$ lies between 1.1 and 1.6 for $J=4t^2/U$.

A mixture of other determinants could have stronger correlations than this average. The [note on mobile dopants](https://github.com/LionSR/physics/blob/main/papers/mobile-dopants/supplementary/bound.md) in this repository derives an upper limit for the antiferromagnetic correlations of all mixtures of Gaussian states that are symmetric under rotations of the spins. We have not tested here whether this experiment exceeds the limit.

## Change of sign along the diagonal

For $t'=0$ the two ends of the diagonal belong to the same sublattice, so their spins are parallel. For $t'=t$ the lattice is triangular. A rotation by 60° turns the diagonal into an axial bond, so the correlation along the diagonal equals the one of axial neighbours, which is negative. The sign must change in between, and only the position of the change is a test. In the same way, the displacement (2,1) becomes equivalent to $(1,-1)$, whose spins are parallel in the alternating pattern and in the 120° pattern.

A classical magnet at zero temperature serves as a comparison. Its spins form a spiral in which the angle between axial neighbours is $Q$ and the angle along the diagonal is $2Q$. With the exchange energies $J$ and $J'$ the energy per site is proportional to $2J\cos Q+J'\cos 2Q$. For $J'>J/2$ the minimum lies at $\cos Q=-J/2J'$, and the correlation along the diagonal is

$$
\cos 2Q=\frac{J^2}{2J'^2}-1 .
$$

It vanishes at $J'/J=1/\sqrt2$. With $J=4t^2/U$ and $J'=4t'^2/U$ this is $t'/t=2^{-1/4}=0.84$, outside the interval between 0.57 and 0.75 in which the measured correlation changes its sign.

The position also depends on the ratio of exchange energy and temperature. The Ising magnet of the next section changes the sign between the same two lattices as the experiment. With the full exchange energy $4t^2/U$ its correlation along the diagonal would still be positive at $t'/t=0.75$.

## Ising magnet

If every site has one atom, a Slater determinant with a fixed axis is a pattern of spins $s_i=\pm1$. Hops between antiparallel neighbours lower its energy. To second order in the hopping the energy is

$$
E=\sum_{\langle ij\rangle}\frac{J_{ij}}{4}\thinspace(s_is_j-1),\qquad J_{ij}=\frac{4t_{ij}^2}{U},
$$

which is the expectation value of the exchange $J_{ij}(\mathbf S_i\cdot\mathbf S_j-\frac14)$ in this pattern. The weight of the pattern is $e^{-E/T}$. In this limit the mixture is an Ising magnet, in which only the components of the spins along the axis interact.

The repulsion of the experiment is not strong enough for this limit to be exact. We therefore multiply both exchange energies, $J$ and $J'$, by one factor for each lattice and fit it to the 23 calculated correlations between different sites. The correlations of the magnet are multiplied by the square of the calculated fraction of singly occupied sites. We solve the magnet exactly on 8 × 8 sites with a transfer matrix. The fit uses no measured value, and no number in Table 1 of the report depends on it.

| $t'/t$ | Factor | Largest deviation | Magnet orders at $T/t$ | Experiment, $T/t$ |
|---|---:|---:|---:|---:|
| 0.0265 | 0.871 | 0.0053 | 0.204 | 0.26 |
| 0.26 | 0.844 | 0.0034 | 0.205 | 0.33 |
| 0.57 | 0.797 | 0.0047 | 0.165 | 0.34 |
| 0.75 | 0.778 | 0.0061 | 0.114 | 0.32 |
| 0.97 | 0.821 | 0.0054 | 0.015 | 0.39 |

The fraction of singly occupied sites is an input from the mixture, and the factor is the only fitted number. Both together reproduce the mixture, so its excess over the experiment is that of an Ising magnet. Without the axial neighbours, the mean correlation of the mixture on the last two maps is only about 0.02, so the largest deviations of the magnet are not small there. The ordering temperature on an infinite lattice follows from [Houtappel's condition](https://doi.org/10.1016/0031-8914%2850%2990130-3)

$$
\sinh^2 2K-2\sinh 2K\thinspace\sinh 2K'=1,\qquad K=\frac{J}{4T},\quad K'=\frac{J'}{4T}.
$$

A magnet whose spins can turn in all directions does not order in two dimensions at any temperature above zero ([Mermin and Wagner](https://doi.org/10.1103/PhysRevLett.17.1133)).

## Size of the lattice and uncertainty of the parameters

On 8 × 8 sites with periodic boundaries, two spins that are four sites apart have this distance in both directions around the lattice, which makes their correlation too strong. The Ising magnet shows how much. From 8 × 8 to 10 × 10 sites its correlations up to three steps change by at most 0.032 on the first lattice, by 0.005 on the second and by less than 0.002 on the others.

For a more precise estimate on the first lattice we use the exact correlations of the magnet on an infinite square lattice ([Montroll, Potts and Ward](https://doi.org/10.1063/1.1703955)), and we neglect the diagonal exchange, which is smaller than the axial one by a factor of 1,400. The averaged mixture keeps a third of the correlation along the axis, so we subtract a third of the change of the magnet from it. The table lists the strength of the correlation, averaged over the two axes or the two diagonals of the lattice. Values for (2,2) and (3,3) in `supplementary/panels.md` differ from these, because the map contains only one of the two diagonals at these distances.

| Displacement | Experiment | Averaged mixture, 8 × 8 sites | Estimate for a large lattice |
|---|---:|---:|---:|
| (1,0) | 0.2599(28) | 0.1426 | 0.1376 |
| (1,1) | 0.1196(31) | 0.0921 | 0.0851 |
| (2,0) | 0.0869(31) | 0.0725 | 0.0628 |
| (2,2) | 0.0439(32) | 0.0495 | 0.0368 |
| (3,0) | 0.0413(31) | 0.0502 | 0.0349 |
| (3,3) | 0.0182(34) | 0.0359 | 0.0178 |

On a large lattice the averaged mixture would not exceed the experiment at any of these distances. Its ratio to the experiment would still grow from one half to about one, so its decay with the distance remains too slow. With a fixed axis the peak of the structure factor at M would be even higher. For the magnet it grows from 11.5 on 8 × 8 to 12.2 on 10 × 10 sites.

With a fixed axis the whole change of the magnet counts. For the five displacements after (1,0) in the table, the mean excess over the experiment falls from 0.118 on 8 × 8 sites to 0.080 on a large lattice. About a third of the deviation on this map thus comes from the periodic lattice. A simulation of the magnet on 32 × 32 sites, made for the audit, gives the same reduction for the mean over all 16 pairs of the map (`supplementary/audit.md`).

The magnet also shows what the uncertainties of $t'/t$, $U/t$ and $T/t$ mean for the calculation. One standard error of each, added in quadrature, changes the correlation of axial neighbours with a fixed axis by 0.055 on the first lattice and by 0.012 to 0.020 on the others. The averaged mixture changes by a third of this. The averaged mixture deviates from the experiment by 7 to 20 times this amount. With a fixed axis the deviation is about twice the uncertainty on the first four lattices and smaller than it on the last one. This estimate treats the errors of $U/t$ and $T/t$ as independent. They are not, because the authors chose $T/t$ for the given $U/t$ such that the axial correlation is right. A larger $U/t$ then goes with a smaller $T/t$, and the two changes partly cancel. The estimate is therefore an upper one.

## Structure factor at zero momentum

The structure factor at Γ is four times the variance of one component of the total spin, divided by the number of sites. It vanishes for a state in which all spins form singlets. In a pattern of spins along one axis, the perpendicular components of different spins are nearly independent. Each singly occupied site then contributes separately, and the perpendicular part of the structure factor is close to the fraction of these sites, 0.94. On the first lattice the mixture has 0.28 along the axis and 0.89 perpendicular to it, which gives the average of 0.69. The published value is 0.27(7).
