# A bound for mixtures of Gaussian states with positive weights

Claim: in every mixture of fermionic Gaussian states with positive weights that is symmetric under spin rotations, the connected correlations of 2S^z in a disk of radius 6.5 lattice spacings obey C(1) + C(sqrt2)/2 >= -0.187. The states can be paired, thermal or spin polarized. `code/src/bound.py` verifies the numerical part in one second.

**One state.** For a Gaussian state write P_ij for the 2 x 2 matrix of <c+_jb c_ia>, F_ij for that of <c_ia c_jb>, m_i = 2<S_i>, and R_ij = |P_ij|^2 + |F_ij|^2 in the Frobenius norm. The one-body density matrix G, including the pairing blocks, satisfies 0 <= G <= 1, so G^2 <= G. The trace over the two spin states of site i gives

    |m_i|^2 + 2 sum_{j != i} R_ij <= 1.

Wick's theorem gives, for i != j,

    4 <S_i . S_j> - m_i . m_j = |P_ij|^2 - 2 |tr P_ij|^2 + <F_ij, 2 F_ij^T - F_ij>,

and the right side is at most 3 R_ij in absolute value.

**Mixtures.** Let A be a real, symmetric and positive semidefinite matrix with 3 |A_ij| <= (A_ii + A_jj) for all i != j. Averaging over the mixture replaces m_i by its deviation from the mean, whose quadratic form with A is not negative. With spin symmetry, C_ij = (4/3)(<S_i . S_j> - <S_i> . <S_j>), and together with the inequality above

    sum_{i != j} A_ij C_ij >= -tr(A) / 3.

**The two distances.** Let D be the matrix with zero diagonal for which C(1) + C(sqrt2)/2 = sum D_ij C_ij in a region of n sites. If A = n D + a is positive semidefinite and 3 n D_ij <= 2a, the sum is at least -a/3. For a = 0.561 both conditions hold for all disks of radius 6.5 with any centre, and for both ways to weight the bonds of a shell, uniformly or first per direction. The program enumerates 203 sets of sites that contain all such disks and proves positivity in integer arithmetic. With a = 0.560 the check fails for 4 of the 812 matrices.

**The experiment.** With the upper end of both error bars, C(1) + C(sqrt2)/2 stays below the bound at five settings, all with doping between -0.03 and 0.03. The published values are corrected for the detection fidelity of 0.98 per spin. Without this correction, that is, times 0.98^2, the setting at -0.028 has the central value -0.186 and lies just above the bound. The other four stay below it with their error bars, the closest at -0.1876. The error bars can be correlated, so no joint confidence level is assigned. The bound does not apply to the sum with signs, whose operators are not density matrices, nor to Eq. (2), which describes one spin component and is not symmetric under spin rotations.

The comparison with [an experiment on the pseudogap](https://github.com/LionSR/physics/tree/main/reproductions/chalopin-2026-pseudogap) in this repository uses a bound of the same kind for five distances.
