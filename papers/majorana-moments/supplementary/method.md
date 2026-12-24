# Method

## Moments

A mode has the Majorana operators gamma_1 = c + c^+ and gamma_2 = -i(c - c^+), and i gamma_1 gamma_2 = 2n - 1. The program stores

    m_S = w^|S| 2^d(S) < i^(|S|/2) prod_{a in S} gamma_a >

for all sets S of the 4L operators with an even number of elements in each parity class that the circuit allows, as a tensor train over the 2L modes with the local basis 1, gamma_1, gamma_2, 2n - 1. Here d(S) counts the modes with both operators in S and w = 0.35. The numbers of operators of either spin are conserved modulo 2, which splits every matrix into four blocks.

A layer of hops rotates the Majorana operators and conserves |S|. The program uses (n_up - 1/2)(n_down - 1/2) in the interaction. This differs from Eq. (1) by a factor that depends only on the conserved particle number. The interaction on a site then leaves products with an even number of the four operators of the site unchanged. A product with an odd number is multiplied by cos(phi/2) and gets an admixture sin(phi/2) of the product with the complementary operators, so |S| changes by 0 or 2 on every site (Eq. (3) shows the case of one operator). Near phi = pi the amplitude sin(phi/2) is close to one, and long products matter more. The symmetry makes phases above pi/2 unnecessary. The two spins alternate their order along the chain and exchange it in every interaction, so that all hops of a layer act on neighbouring modes of the train. The last layer of a step equals the first of the next, and both are applied as one. A step costs two sweeps.

An occupation is a product with |S| = 2, a pair occupation has |S| at most 4. All of them are read from the train after every step.

## Truncation

After a gate on two modes, every bond keeps at most chi vectors, chosen as follows.

1. The moments that involve any operators on one side of the bond and only the nearest mode on the other side are kept exactly, in both directions. A truncation thus changes no occupation, and the mean particle numbers are conserved. That these numbers do not fluctuate is imposed only at the end. This is the idea of density matrix truncation (Phys. Rev. B 97, 035127).
2. The rest is approximated by a pivoted Cholesky factorization of its weighted Gram matrix. On the side ahead of the sweep, a product whose farthest operator is r modes beyond the bond has the weight 0.4^r in this matrix. The block that is odd in both spins counts three times.
3. The rank is 1.30, 1.10, 0.85 and 0.58 times the nominal rank in steps 1 to 10, 11 to 20, 21 to 26 and 27 to 30, because early errors enter all later steps.

The factor w^|S| in the moments shifts the error to long products. Without truncation all these choices cancel, and the result is exact (tested on 2 and 4 sites to 2e-15).

The four weights 0.35, 2, 0.4 and 3 and the schedule of the rank were chosen by comparison with exact results on 16 sites at phi = 0.4 and are the same in all runs.

Finally the known symmetries are imposed on the tables (`project` in `code/src/moments.py`). The occupations are averaged with their image under reflection combined with particle-hole exchange. The pairs are replaced by the closest ones whose sums over one mode follow from fixed particle numbers, then averaged in the same way. This lowers the errors at phase 0.4 and rank 96 from 0.0028 and 0.0025 to 0.0026 and 0.0023. The time is proportional to L T chi^3 for T steps.

## Error measure

For a table of <n_p n_q> after steps 1 to 30, `occupations` is the root mean square difference over the 2L diagonal entries and all steps, and `pairs` over the L(2L-1) pairs p < q. For 60 sites these are 120 and 7140 values per step. The same measure is applied to the processor. Its published values do not have the symmetries that we impose on ours. If they are imposed there as well, its errors fall from 0.0098 and 0.0078 to 0.0080 and 0.0063. The windows of 14 sites do not change.

## References

- **Exact states**: 16 sites, all steps, with ffsim (`circuit.py exact`).
- **Free fermions**: 60 sites at phi = 0, and by the symmetry at pi.
- **Transverse contraction** (`transverse.py`): 60 sites at every other phase. It contracts the same circuit along the chain (Bañuls et al., Phys. Rev. Lett. 102, 240603; Ouyang et al., arXiv:2608.13805) and compresses the history of a bond in time. It shares the gate matrices and the final projection with `moments.py`, but neither the truncation nor the direction of the contraction.

## Windows

`circuit.windows` follows the coherent cores of arXiv:2612.29058: exact states of all windows of W sites minus those of their overlaps, for occupations and covariances. Because the Neel state is periodic, one window of each size is enough. The tables use exact states from ffsim. For the times, `windows.cc` evolves the same states in single precision on one core. Both agree to 2e-7.
