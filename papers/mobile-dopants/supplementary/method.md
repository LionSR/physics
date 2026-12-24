# Method

## The frame of the hole

**Transformation.** The state |r; s> has the hole at r and the spin s(r') at every other site r'. Relative to the hole the spins are sigma(x) = s(r + x) with x != 0. The transformation of Lee, Low and Pines (Phys. Rev. 90, 297) is

    S = exp(-i R . P),    S |r> |sigma> = |r; s>,

where R is the position of the hole and exp(-i a . P) shifts all spins by a. It turns the spins relative to the hole into spins on the lattice.

**A hop.** Let h_d be the hop of the hole by d. It takes the hole from r to r + d and the spin at r + d to r. Then

    S^+ h_d S = (shift of |r> by d) T_d,
    (T_d sigma)(x) = sigma(x + d) for x != -d,    (T_d sigma)(-d) = sigma(d).

All spins move by -d, and the spin that the hole passes ends behind it. Nothing else depends on r, so the momentum k of |r> is conserved. It is the momentum of the whole lattice, and the shift by d is the number exp(-i k . d). This is Eq. (3). With the sign (-1)^(index of the hole) in the definition of the basis states, c^+_{r,s} c_{r+d,s} is -h_d for all r, d and spins. `code/src/frame.py` checks both statements on all 960 hops of a 3 x 2 torus.

**The Hamiltonian.** At momentum k it is the sum of t_d exp(-i k . d) T_d over all hops, with t_d = t or t', plus the exchange of the spins around a hole at rest. To second order in the hopping there are also hops over two sites, some with an exchange of a spin next to the hole.

**What the frame does not change.** S maps every snapshot onto one snapshot. The weights w(x) of Eq. (1) are therefore the same in both frames.

## A Gaussian state that starts from fixed spins

A state with fixed occupations is Gaussian. A small change of a Gaussian state is a sum of products of two fermion operators applied to it, so it contains only configurations that differ from the first one in the occupation of at most two modes (a mode is one site with one spin). A hop or an exchange that changes the spins reverses at least two of them, which changes four modes. Its expectation value and the first derivative of this value along all Gaussian states are then zero. The imaginary-time flow of Gaussian states follows this derivative and stays where it starts.

The exceptions are hops that leave all spins unchanged, such as a diagonal hop in a perfect Neel state. A hop to a neighbour leaves 2^-11, 2^-29 and 2^-55 of all spin states unchanged on 4 x 4, 6 x 6 and 8 x 8 sites. `code/src/one_determinant.py` tested 12000 cases with random spins. In none of them was the hopping energy or its derivative different from zero.

## Local weights

The windows W are open and have 3 x 3, 2 x 3, 3 x 2 and 2 x 2 sites, in all positions, with c_W = 1, -1, -1 and 1. Every bond then counts once. This is the inclusion and exclusion of cluster methods (Phys. Rev. 81, 988; Phys. Rev. Lett. 97, 187202) applied to the logarithm of the weight of a single snapshot.

- **Without dopants** the second factor of Eq. (2) is absent, and the windows belong to the Hubbard model. On 16, 36 and 64 sites at T = t/4 the correlation C(1) agrees with the sum with signs to 2%, after a factor 1.099 for the doubly occupied sites that the snapshots of the windows do not contain. This factor is exact on 12 sites (Fig. 2b).
- **With one hole** the windows and the cluster belong to the model of second order in the hopping, and the hole rests in all windows. The cluster K has the 13 sites with |x| + |y| <= 2.

For Fig. 2(c) the first factor is replaced by the exact weight of all spins with the hole at rest, and K has 1, 5, 9 or 13 sites.

## Superpositions

For every snapshot x we superpose x itself, ten states along its Gaussian path in imaginary time, and one state from every path that starts with two neighbouring spins exchanged, and project on total spin. The method is that of arXiv:2611.19313. At T = t/4 without dopants, C(1) is 11, 17, 32 and 39% too small on 12, 16, 36 and 64 sites. With one hole on 12 sites and t' < 0, the pair across the hole is 40% too weak at the same temperature. Every determinant contains at most one additional exchange, while the number of exchanges in the thermal state grows with the lattice.

## Sum with signs and positive mixture

Both come from the reproduction record named in `data/README.md`. The temperature of every setting, T/t = 0.22 to 0.46, is fixed by the measured C(1). The sum with signs then gives 85 of 158 other measured values within two combined standard errors, and the positive mixture 17 of 192. The pair across a dopant is antiparallel in the sum with signs for both kinds of dopants. Next to holes it is on average half as large as measured.
