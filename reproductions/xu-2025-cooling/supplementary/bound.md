# A limit for mixtures of states of independent atoms

**Claim.** Take any mixture of fermionic Gaussian states with positive weights that is symmetric under spin rotations. In a disk with a radius of five sites, its connected correlations of $m_i=2S^z_i$ obey $C(1)+C(\sqrt2)/2\ge-571/3000\approx-0.190$. In a disk of radius three the limit is $-613/3000\approx-0.204$. A Gaussian state is a state in which the atoms are independent of each other. It can be paired, thermal or spin polarized. `code/figure-reproduction/bound.py` verifies the numerical part in one second.

## One state

For a Gaussian state write $P_{ij}$ for the $2\times2$ matrix of $\langle c_{jb}^\dagger c_{ia}\rangle$ with the spin indices $a,b$, $F_{ij}$ for that of $\langle c_{ia}c_{jb}\rangle$, $\mathbf m_i=2\langle\mathbf S_i\rangle$, and $R_{ij}=\Vert P_{ij}\Vert^2+\Vert F_{ij}\Vert^2$ with the Frobenius norm. The one-body density matrix $G$, including the pairing blocks, satisfies $0\le G\le1$, so $G^2\le G$. The trace over the two spin states of site $i$ gives $\sum_jR_{ij}\le\mathrm{tr}(P_{ii})$. With $2\Vert P_{ii}\Vert^2=\mathrm{tr}(P_{ii})^2+|\mathbf m_i|^2$ it follows that

$$
|\mathbf m_i|^2+2\sum_{j\ne i}R_{ij}\le1.
$$

An atom can therefore share only a limited amount of correlation with all others together. Wick's theorem gives, for $i\ne j$,

$$
4\langle\mathbf S_i\cdot\mathbf S_j\rangle-\mathbf m_i\cdot\mathbf m_j=\Vert P_{ij}\Vert^2-2|\mathrm{tr}(P_{ij})|^2+\langle F_{ij},2F_{ij}^T-F_{ij}\rangle ,
$$

and the right side is at most $3R_{ij}$ in absolute value.

## Mixtures

Let $A$ be a real, symmetric and positive semidefinite matrix with $3|A_{ij}|\le A_{ii}+A_{jj}$ for all $i\ne j$. Averaging over the mixture replaces $\mathbf m_i$ by its deviation from the mean. The quadratic form of these deviations with $A$ is not negative, and their squared lengths are not larger than before. With spin symmetry $C_{ij}=\frac43\left(\langle\mathbf S_i\cdot\mathbf S_j\rangle-\langle\mathbf S_i\rangle\cdot\langle\mathbf S_j\rangle\right)$, and together with the inequalities above

$$
3\sum_{i\ne j}A_{ij}C_{ij}+\mathrm{tr}(A)\ge\sum_{i\ne j}\left(A_{ii}+A_{jj}-3|A_{ij}|\right)\overline{R_{ij}}\ge0 ,
$$

where the bar is the average over the mixture. It follows that $\sum_{i\ne j}A_{ij}C_{ij}\ge-\mathrm{tr}(A)/3$.

## Two distances

Let $D$ be the matrix with zero diagonal for which $C(1)+C(\sqrt2)/2=\sum_{i\ne j}D_{ij}C_{ij}$ in a region of $n$ sites. If $A=nD+a$ is positive semidefinite and $3nD_{ij}\le2a$, then $C(1)+C(\sqrt2)/2\ge-a/3$. For $a=0.571$ both conditions hold for all disks of radius five with any centre, and for $a=0.613$ for all disks of radius three. They hold for both ways to weight the bonds of the same length, uniformly or first per direction, and also for every mixture of the two.

The program enumerates 64 sets of sites that contain all disks of radius five, and 31 sets for radius three. It proves positivity for all 380 matrices in integer arithmetic, so rounding cannot affect the result. With constants that are smaller by 0.001, the check fails for 2 of the 256 matrices with radius five and for 4 of the 124 with radius three.

## The experiment

The measured values are $C(1)=-0.3563(138)$ and $C(\sqrt2)=0.2350(160)$, which gives $-0.2388$. If both values move to the upper end of their error bars, the sum is $-0.2170$, still below both limits. The Methods of the paper and the caption in version 2 on arXiv state a radius of five sites. The caption in the journal states three, so we checked both.

- The two error bars can be correlated, so this statement has no joint confidence level.
- The averages over the region are assumed to be uniform. Other weights change the limit.
- The limit does not hold for superpositions of Gaussian states or for sums in which weights can be negative. The theory with virtual hops ($-0.250$) and the published simulation ($-0.252$ at $T=0.046t$) lie below it.

The note on [mobile dopants](https://github.com/LionSR/physics/blob/main/papers/mobile-dopants/supplementary/bound.md) in this repository uses the same proof for another experiment. The proof was first written for [gaussianx](https://github.com/LionSR/gaussianx/blob/a097f8b82543826748cbfefbbfd6ff4d87f18d6e/benchmarks/hubbard_microscope/bounds.md).
