# What an image shows during virtual hops

This file derives the formula of the second theory in `paper/report.md`. The program is the function `virtual_hops` in `code/figure-reproduction/compare.py`.

## The measured spin in terms of the Heisenberg model

Let $P$ project on the states with exactly one atom on every site, and let $K$ be the hopping part of the Hubbard model. One hop out of these states creates an empty and a doubly occupied site and costs the energy $U$. With

$$
A=\frac{(1-P)KP}{U}
$$

a low-energy state of the Hubbard model is $(1-A-\frac12A^\dagger A)|s\rangle$ up to second order in $t/U$, where $|s\rangle$ is a state of the spins alone. The last term keeps the norm. The measured quantity $O=m_im_j$ with $m_i=n_{i\uparrow}-n_{i\downarrow}$ is diagonal in the occupation numbers. In the state $|s\rangle$ its expectation value is therefore that of the operator

$$
O_{\mathrm{image}}=POP+A^\dagger OA-\tfrac12\left(A^\dagger APOP+POPA^\dagger A\right).
$$

A hop between the neighbours $a$ and $b$ needs opposite spins in a singlet. Hops on different bonds lead to different states, so

$$
A^\dagger A=\sum_{\langle ab\rangle}w(1-\boldsymbol\sigma_a\cdot\boldsymbol\sigma_b),\qquad w=\left(\frac tU\right)^2,
$$

where $\boldsymbol\sigma_a$ are the Pauli matrices of the spin at site $a$. Each term is the probability that an image catches a hop on this bond. It is $4w$ for a singlet and zero for a triplet. During the hop $m_a=m_b=0$.

## The three cases

Let $C(\mathbf d)=\langle\sigma^z_i\sigma^z_j\rangle$ be the correlation in the Heisenberg model for the displacement $\mathbf d$ from $i$ to $j$. The state has no preferred spin direction, so the $x$ and $y$ components have the same correlations. Bonds that touch neither $i$ nor $j$ do not contribute, because $A^\dagger OA$ and the last term cancel. For the other bonds $A^\dagger OA=0$, and only the last term remains.

- **Bond from $i$ to another site $e$.** With $\frac12\left(\boldsymbol\sigma_i\cdot\boldsymbol\sigma_e\sigma^z_i+\sigma^z_i\boldsymbol\sigma_i\cdot\boldsymbol\sigma_e\right)=\sigma^z_e$ the contribution is $w[C(e,j)-C(i,j)]$. The same holds for the bonds of $j$.
- **Bond between $i$ and $j$.** The contribution is $w[1-3C(\mathbf d)]$.
- **The same site, $i=j$.** Here $O=m_i^2$, and each of the four bonds contributes $-w[1-3C(1)]$. The sum is minus the probability that the site looks empty.

For a translation-invariant state on the square lattice this gives

$$
C_{\mathrm{image}}(\mathbf d)=C(\mathbf d)+2w\sum_{\mathbf e}\left[C(\mathbf d+\mathbf e)-C(\mathbf d)\right]
$$

for all $|\mathbf d|>1$, where $\mathbf e$ runs over the four neighbours of a site. The same expression holds for $|\mathbf d|=1$ after subtracting $w[1+C(\mathbf d)]$, and for $\mathbf d=0$ after adding $4w[1+C(1)]$. The sum over all displacements does not change, because hops conserve the total spin.

For any hopping amplitudes $t_{ij}$ the same result in matrix form is $C-L(W)C-CL(W)+L(W\circ(1+C))$, with $W_{ij}=|t_{ij}/U|^2$, the elementwise product $\circ$ and $L_{ij}(W)=\delta_{ij}\sum_kW_{ik}-W_{ij}$. The library gaussianx contains this form, and `code/src/sample.py` uses it.

## The squared staggered moment

Let $M$ be the mean of $(-1)^{d_x+d_y}C(\mathbf d)$ over the 113 displacements with $|\mathbf d|\le6$, and $M'$ the same mean with $C(\mathbf d)$ replaced by the average of $C$ over the four neighbours of $\mathbf d$. Then

$$
M_{\mathrm{image}}=M+8w\left[M'-M+\frac{1+C(1)}{113}\right].
$$

The table `data/thermometer.csv` contains $M$ (`moment`), $M'$ (`shifted`) and $C(1)$ (`nearest`) at 26 temperatures.

## Size of the correction

In an ordered antiferromagnet $C(\mathbf d+\mathbf e)\approx-C(\mathbf d)$, and the correlations shrink by the factor $1-16w$. For $U=8.3t$ this is 0.77. The calculated factors at $T=0.046t$ are 0.79 for nearest neighbours, 0.74 for diagonal neighbours, 0.75 at distance two, and 0.76 to 0.77 at all distances from $\sqrt8$ on.

## What the formula leaves out

**The state of the spins.** The state $|s\rangle$ is a thermal state of the Heisenberg model with $J=4t^2/U$. The next terms of the spin model are of order $t^4/U^3$. They couple second and third neighbours and the four spins of a plaquette. Relative to $J$ they are of order $(t/U)^2$, so in general they change the correlations at the same order as the formula above. For nearest neighbours near zero temperature the change begins only at the next order, because their correlation is already the strongest possible. [Delannoy et al.](https://arxiv.org/abs/cond-mat/0412033) derived both effects and found that they act in opposite directions on the staggered moment. A theory that is complete to this order needs these terms in the sampled model.

**Higher orders of the image.** At $U=8t$ the next orders of the formula are not small. The published simulation has 11% empty and doubly occupied sites at $T=0.1t$ (Extended Data Fig. 4c of the journal article), and the formula gives 15%.

Figure 3 of the report shows the sum of both, by comparison with the published simulation of the Hubbard model. Two arguments separate them.

The first concerns the nearest neighbours and the empty sites. The ground state of the Heisenberg model has the lowest possible mean of $\boldsymbol\sigma_i\cdot\boldsymbol\sigma_j$ for neighbours, so no state of the spins without a preferred direction has a stronger correlation $C(1)$ than $-0.4463$. The samples have $-0.4459$ at $T=0.046t$. A change of the spin state can therefore hardly strengthen the correlation of nearest neighbours, although the exact simulation is stronger than the theory with virtual hops. The probability that a site looks empty is $4w[1-3C(1)]$ in the formula, and a value of 11% would need a much weaker correlation, about $-0.25$ at $U=8t$. No change of the spin state explains both deviations, so they come from higher orders in $t/U$.

The second argument is an exact calculation for 2 × 3 sites at $U=8.3t$. The states without a real hop are the 20 lowest ones with equal numbers of both spins, and their parts with one atom on every site determine the spin state that belongs to the exact ground state. The table lists the error of the formula with the Heisenberg ground state, exact minus calculated and positive if the exact correlation is stronger, and its two parts (`code/figure-reproduction/checks.py`).

| Steps between the sites | Error of the formula | From the state of the spins | From higher orders |
|---:|---:|---:|---:|
| 0 | +0.024 | +0.000 | +0.024 |
| 1 | +0.016 | −0.003 | +0.019 |
| 2 | +0.027 | +0.015 | +0.012 |
| 3 | +0.060 | +0.057 | +0.004 |

For nearest neighbours and for the share of empty sites the higher orders decide, and at the largest distance the state of the spins does. Six sites are far from a large lattice, so the table shows the trend and not the size of the effects in the experiment.

## Test with an exact solution

On a ring of four sites with four atoms, symmetry fixes the ground state of the spins, so the terms that are left out cannot change it. The correlations of the Heisenberg ground state are $-2/3$ between neighbours and $1/3$ across the ring. `code/figure-reproduction/checks.py` compares the formula with the exact ground state of the Hubbard model.

| $U/t$ | Largest error of the formula | Largest error without the term $L(W\circ(1+C))$ |
|---:|---:|---:|
| 20 | 0.0010 | 0.0027 |
| 40 | 0.000069 | 0.00049 |
| 80 | 0.0000044 | 0.00011 |

The error of the complete formula falls as $(t/U)^4$, and without the last term only as $(t/U)^2$.
