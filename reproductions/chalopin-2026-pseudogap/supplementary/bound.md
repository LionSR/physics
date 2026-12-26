# A limit for spin correlations in mixtures of Gaussian states

This file proves the limit $B\ge-1/3$ of Fig. 3 in `paper/report.md` and gives its numbers. `code/figure-reproduction/bound.py` checks the numerical part in one second.

## Statement

Every site $i$ has two modes, one for each spin state, with $2\mathbf S_i=c_i^\dagger\boldsymbol\sigma c_i$. The experiment measures the connected product of $2S^z$ on two sites. If no spin direction is preferred, this product is

$$
C_{ij}=\frac43\bigl(\langle\mathbf S_i\cdot\mathbf S_j\rangle-\langle\mathbf S_i\rangle\cdot\langle\mathbf S_j\rangle\bigr).
$$

Let $A$ be a real, symmetric and positive semidefinite matrix with $3|A_{ij}|\le A_{ii}+A_{jj}$ for all $i\ne j$. Then every mixture of Gaussian states with positive weights that is symmetric under spin rotations obeys

$$
\sum_{i\ne j}A_{ij}C_{ij}\ge-\frac13\mathrm{tr}\thinspace A .
$$

The states of the mixture can be paired, thermal or spin polarized. The sum counts every pair in both orders.

## One Gaussian state

Let $P_{ij}$ be the $2\times2$ matrix with the elements $\langle c_{jb}^\dagger c_{ia}\rangle$, $F_{ij}$ the one with the elements $\langle c_{ia}c_{jb}\rangle$, $\mathbf m_i=2\langle\mathbf S_i\rangle$ the spin of site $i$, and $n_i=\mathrm{tr}\thinspace P_{ii}$ its density. With the Frobenius norm, $R_{ij}=\Vert P_{ij}\Vert^2+\Vert F_{ij}\Vert^2$ measures how strongly atoms are shared or paired between two sites.

**The amount of sharing.** The one-body density matrix $G$, including the pairing blocks, has eigenvalues between 0 and 1, so $G^2\le G$. The trace of this inequality over the two spin states of site $i$ gives $\sum_jR_{ij}\le n_i$, where the sum includes $j=i$. Since $2\Vert P_{ii}\Vert^2=n_i^2+|\mathbf m_i|^2$,

$$
|\mathbf m_i|^2+2\sum_{j\ne i}R_{ij}\le2n_i-n_i^2\le1 .
$$

A site with a large fixed spin therefore shares little with other sites.

**The correlation from shared atoms.** Wick's theorem and the completeness relation of the Pauli matrices give, for $i\ne j$,

$$
q_{ij}=4\langle\mathbf S_i\cdot\mathbf S_j\rangle-\mathbf m_i\cdot\mathbf m_j=\Vert P_{ij}\Vert^2-2|\mathrm{tr}\thinspace P_{ij}|^2+\mathrm{Re}\thinspace\mathrm{tr}\bigl[F_{ij}^\dagger(2F_{ij}^{T}-F_{ij})\bigr].
$$

Because $|\mathrm{tr}\thinspace P_{ij}|^2\le2\Vert P_{ij}\Vert^2$ and $|\mathrm{tr}\thinspace F_{ij}^\dagger F_{ij}^T|\le\Vert F_{ij}\Vert^2$, it follows that $|q_{ij}|\le3R_{ij}$.

## Mixtures

Let $\mathbb E$ be the average over the members of the mixture, and $\Delta\mathbf m_i=\mathbf m_i-\mathbb E\mathbf m_i$. The connected correlation of the mixture has two parts,

$$
3C_{ij}=\mathbb E[\Delta\mathbf m_i\cdot\Delta\mathbf m_j]+\mathbb E[q_{ij}] .
$$

They are the two reasons for a correlation that the report names. The first comes from fixed patterns of the spins and the second from shared atoms.

**Patterns.** Since $A$ is positive semidefinite, $\sum_{ij}A_{ij}\mathbb E[\Delta\mathbf m_i\cdot\Delta\mathbf m_j]\ge0$ if the sum includes $i=j$. The sum over $i\ne j$ alone is therefore at least $-\sum_iA_{ii}\mathbb E|\Delta\mathbf m_i|^2\ge-\sum_iA_{ii}\mathbb E|\mathbf m_i|^2$. The first inequality of the last section gives

$$
-\sum_iA_{ii}\mathbb E|\mathbf m_i|^2\ge-\mathrm{tr}\thinspace A+2\sum_{i\ne j}A_{ii}\mathbb E R_{ij}=-\mathrm{tr}\thinspace A+\sum_{i\ne j}(A_{ii}+A_{jj})\mathbb E R_{ij},
$$

because $R_{ij}=R_{ji}$.

**Shared atoms.** The second part is at least $-3\sum_{i\ne j}|A_{ij}|\thinspace\mathbb E R_{ij}$. Together,

$$
3\sum_{i\ne j}A_{ij}C_{ij}\ge-\mathrm{tr}\thinspace A+\sum_{i\ne j}\bigl(A_{ii}+A_{jj}-3|A_{ij}|\bigr)\mathbb E R_{ij}\ge-\mathrm{tr}\thinspace A ,
$$

which is the statement.

**The limit can be reached.** For two sites with $A_{11}=A_{22}=1$ and $A_{12}=2/3$ it reads $C_{12}\ge-1/2$. Two atoms in the symmetric orbital of the two sites have exactly $C_{12}=-1/2$. A pair with total spin zero has $C_{12}=-1$, which no such mixture reaches.

## The five shortest distances

We take the 145 sites with $x^2+y^2<49$, which agree with the region in Fig. S5 of the paper. The rows of a matrix $W$ contain the pattern

$$
\begin{pmatrix}1&2&1\cr 2&4&2\cr 1&2&1\end{pmatrix}
$$

at every position, including those that overlap the edge of the region. The matrix $A=W^TW$ is positive semidefinite. Its diagonal is 36. Its other elements are $k_d=24,16,6,4,1$ for two sites at the distance $d=1,\sqrt2,2,\sqrt5,\sqrt8$, and zero beyond. The condition $3k_d\le72$ holds, with equality for nearest neighbours.

All directions with the same length are equivalent under the symmetries of the region. If $C(d)$ is the average over the $M_d=528,504,476,912,428$ ordered pairs at the distance $d$, the limit becomes

$$
B=\frac{1}{36\cdot145}\sum_dk_dM_d\thinspace C(d)\ge-\frac13 .
$$

In numbers, $B=2.43\thinspace C(1)+1.54\thinspace C(\sqrt2)+0.55\thinspace C(2)+0.70\thinspace C(\sqrt5)+0.08\thinspace C(\sqrt8)$. In an antiferromagnet $C(1)$ and $C(\sqrt5)$ are negative and the other three are positive. The sum is therefore most negative if nearest neighbours are strongly correlated and the correlation falls off quickly with distance.

| State | $B$ | Mixture of Gaussian states |
|---|---:|---|
| Empty lattice | 0 | yes |
| Perfect antiferromagnet, averaged over all directions, $C(d)=\pm1/3$ | −0.3175 | yes |
| Limit | −0.3333 | |
| Data set of Fig. 2a ($T/t=0.288$, $\delta=-0.001$) | −0.424 | excluded |
| 66 pairs of nearest neighbours with total spin zero, 13 empty sites | −0.6069 | no |

Because of the antiferromagnet, no limit for these weights can be higher than −0.3175.

## The measurements

`data/bounds.csv` contains $B$ for all 119 data sets. The upper end of a bar in Fig. 3 has all five correlations at the upper ends of their error bars, which is the choice that favours the mixture most.

- 39 data sets lie below the limit with their central values, 21 with the upper ends of the bars, and 10 with bars of twice the length.
- The 21 data sets have dopings up to 0.074 and $T/t$ between 0.22 and 0.40. All 15 data sets with $|\delta|<0.03$ and $T/t<0.41$ are among them. The other 11 data sets with $|\delta|<0.03$ have $T/t>0.44$, and their bars reach above the limit.
- The lowest value is $B=-0.454$ at $T/t=0.264$ and $\delta=-0.003$, with a bar of 0.060.
- The published values are divided by the square of the detection fidelity 0.981 to correct for lost atoms. Without this correction, 33 data sets lie below the limit with their central values and 13 with the upper ends of the bars.

## What the limit assumes

- **Equivalent spin directions.** The Hubbard model and a gas with equal numbers of both spin states have this symmetry. The experiment measures only one spin direction and cannot confirm it.
- **Equal weights.** All pairs of the region at the same distance have the same weight. Another region or other weights change the limit.
- **Error bars.** The five error bars can be correlated, and data sets with overlapping doping intervals share snapshots. We assign no joint confidence to the 21 data sets. The weights were chosen for this test and not before the measurement, so the test is exploratory.

The limit does not hold for superpositions of determinants. It does not hold for determinant Monte Carlo either, whose sum contains Gaussian operators that are not density matrices. The single determinants of Table 1 are a mixture of Gaussian states with a preferred direction. Their correlation along this direction can exceed the limit, but their average over all directions cannot.

The same inequality is applied to another experiment in the [note on mobile dopants](https://github.com/LionSR/physics/blob/main/papers/mobile-dopants/supplementary/bound.md).
