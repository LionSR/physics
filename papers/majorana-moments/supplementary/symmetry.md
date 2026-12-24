# The period of the interaction phase

`python code/src/circuit.py symmetry` tests the theorem, the outcomes at phase pi, the first step and the loss of the period for other orders of the layers on 4 to 12 sites in a few seconds. The numbers on windows are in `data/windows.csv` and those on continuous time in `data/continuous.csv` (`code/src/controls.py`).

## Setting

The chain is open and has L sites, j = 0, ..., L-1. In layer A, spin up hops on the bonds (j, j+1) with even j and spin down on those with odd j. In layer B it is the reverse. A hop on a bond is any unitary on the two orbitals of that bond. The interaction is K = exp(-i phi D), where D is the number of doubly occupied sites. Odd steps are A, K, B and even steps are B, K, A, so that equal layers meet between two steps:

    A K B | B K A | A K B | B K A | ...

The circuit starts from a state x0 with fixed occupations. P(x) is the probability of the occupations x after t steps.

## Theorem

Adding pi to the phases of all K leaves P(x) unchanged for every x and t. This holds for every x0 with any numbers of particles, for any hops, which may differ from bond to bond and from step to step, for any phases, which may also differ from step to step and from site to site, and for even and odd L.

**A parity identity.** Let N_j be the number of particles with spin up on the sites 0 to j, N_{-1} = 0, and b_j = n_{j,down} + n_{j+1,down} with n_{L,down} = 0. Then

    sum_j N_j b_j = sum_j (N_j + N_{j-1}) n_{j,down} = sum_j (n_{j,up} + 2 N_{j-1}) n_{j,down},

so D = sum_j N_j b_j modulo 2. The factor that phase pi adds is therefore K_pi = exp(-i pi D) = E O, where E is the product of (-1)^(N_j b_j) over all even j and O the product over all odd j. Both are diagonal in the occupations, and E^2 = O^2 = 1.

**E commutes with layer B, and O with layer A.** Take an even j. In a layer B, spin up does not cross the bond (j, j+1), so N_j does not change, and spin down moves on this bond but on neither neighbouring one, so b_j does not change. For odd j the same holds in a layer A. The last site fits in: b_{L-1} = n_{L-1,down} does not change in the layer in which spin down hops on bonds with the parity of L-1, because the bond (L-1, L) does not exist.

**Cancellation.** Adding pi turns every K into K E O. Two successive K are separated by B B or by A A. Across B B the two factors E on either side meet, and their product is 1. Across A A this happens to the two factors O.

**What remains.** The O of the first step commutes with the layer A before it and acts on x0, where it is a sign. The last step keeps one factor: E if t is odd, since a layer B follows the last K, and O if t is even, since a layer A follows. It commutes with this layer and acts on the final state. The state at phase phi + pi is thus the state at phi with one sign for every configuration x, up to an overall sign. The sign drops out of P(x).

**Reflection.** For real hops exp[i theta (c_j^+ c_{j+1} + h.c.)] complex conjugation reverses theta and phi. The staggered sign c_j -> (-1)^j c_j restores theta and changes occupation states only by a sign. Hence P(phi) = P(-phi), and with the period P(phi) = P(pi - phi).

## Free fermions at phase pi

At phi = 0 the two spins are independent, so for every phi that is a multiple of pi

    P(x) = |det V_up[x_up, x0_up]|^2 |det V_down[x_down, x0_down]|^2,

where V is the L x L matrix of all hops of one spin. All averages over outcomes and samples of them cost a time polynomial in L.

The state itself is not free at phi = pi. A free state with fixed numbers of both spins is a product of one determinant for each spin and has Schmidt rank 1 between them. After the first layer from the Neel state, spin up has one particle on each of the L/2 bonds (2k, 2k+1), and spin down has one on each of the L/2 - 1 bonds (2k+1, 2k+2) and one at rest on site 0. Let u_k = 1 if the particle with spin up is on the right site of its bond, and v_k = 1 if the particle with spin down is on the left site of its bond. K multiplies the product state by g^D with g = exp(-i phi) and

    D = (1 - u_0) + sum_k [v_k u_k + (1 - v_k)(1 - u_{k+1})].

The Schmidt rank between the spins is the rank of the matrix g^D with rows u and columns v. Up to a factor, its row u is the tensor product over k of the vectors (g^(1-u_{k+1}), g^(u_k)). The last u appears only in the last vector. The difference of the rows with its two values is proportional to (1, 0) in the last place if g is not 1, so the rows also span (0, 1) there, and by induction the whole space. The rank is 2^(L/2-1). The second layer acts on each spin alone and does not change it. For L = 60 it is 2^29 = 536,870,912.

## The first step

After one step P(x) does not depend on phi at all. Layer A fixes N_j for odd j from x0 and layer B fixes it for even j from x, and the same holds for spin down. Every x therefore has a single path, and phi enters only through its sign or phase.

## Why windows fail at weak interaction

Without interaction, a particle moves by up to about 2Jt = 12 sites in 30 steps. In a window of 14 sites it then feels both edges, and the subtraction of the overlaps does not remove this. For free fermions the errors of windows are 0.044 and 0.041 (occupations and pairs) for 14 sites, 0.00002 and 0.018 for 18 sites, and 0.0035 for the pairs with 24 sites. The interaction scatters the particles and shortens the distance over which they move freely. After 30 steps the range of the covariances (root mean square distance) is 15 sites at phi = 0, 5 at 0.4, and 2.4 between 1.2 and 1.6.

## Why doubly occupied sites are rare near pi/2

Equal layers meet, so a given hop acts twice in a row and then again after two gates K. A hop of a single particle that creates or removes a doubly occupied site gets the phase exp(-i phi) from each K. To lowest order in the hop, the amplitudes of successive pairs of layers differ by exp(-2 i phi). They add up near phi = 0 and pi, as for free fermions, and cancel near pi/2 (Fig. 1b).

Windows do not need this interference to work near pi/2. If the sign of phi alternates from step to step, the repeated hops add up at every phi, and 0.25 of the sites are doubly occupied at pi/2, as for free fermions. Windows of 13 and of 15 sites then differ by less than 0.001 at pi/2, against 0.003 and 0.004 with a fixed sign. At phi = 0.4 they differ by 0.084 and 0.066, against 0.002 and 0.008 with a fixed sign.

## Other orders of the layers

The period belongs to the order of the layers and not to the Hubbard model. It is lost if every step is A, K, B, because two different layers then lie between successive K, and also if both spins hop on the same bonds in the same layer. On 6 sites within 9 steps, adding pi then changes single probabilities by up to 0.87 and 0.36 (largest value for phi = 0, 0.2, 0.4, 0.8 and 1.2).

## Consequences for the experiment

The runs of arXiv:2605.04025v2 on 31 sites start from a Neel state with a vacancy, to which the theorem applies. They use J dt = 0.2 for U/J up to 4, 0.15 for 6, 8 and 10, and 0.1 for 12 and 14. All phases lie below pi/2. The largest is 1.5 at U = 10J, where the same circuit is also that of U = pi/dt - 10J = 10.9J.

The period also shows in the test of the step size of the same work (Fig. S9, a classical simulation of 10 sites). It includes U = 15J with J dt = 0.15, a phase of 2.25, whose outcomes are those of U = 5.9J. The occupations of this circuit deviate from the Hubbard model in continuous time by 0.19 at 15J and by 0.03 at 5.9J. Already at U = 10J and J dt = 0.15 the deviation is 0.09. The circuit thus follows the Hubbard model only well below pi/(2 dt).
