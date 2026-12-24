# Checks and limits with their numbers

`code/figure-reproduction/checks.py` prints the numbers of this file, unless another program or source is named. Energies and temperatures are in units of $t$.

## Checks

- **Source data.** `code/src/workbook.py` reads `data/source.csv` from the source data of the journal article. A fresh download has the checksum that was recorded when the table was made, and the new table is byte-identical. The markers and error bars of Fig. 3d in the vector graphics of version 2 on arXiv agree with these values within 0.00002. The downloaded files are not part of this folder.
- **Formula for virtual hops.** On a ring of four sites the formula agrees with the exact ground state of the Hubbard model up to an error of order $(t/U)^4$ (`supplementary/virtual_hops.md`).
- **Reasons for the deviation.** An exact calculation for 2 × 3 sites separates the higher orders in $t/U$ from the change of the spin state (`supplementary/virtual_hops.md`).
- **Two programs for the formula.** `data/comparison.csv` was made with the matrix form in gaussianx. `code/figure-reproduction/compare.py` uses a few lines of NumPy, and all values agree within $10^{-16}$.
- **Samples against a known energy.** The energy of the ground state of the Heisenberg model on an infinite square lattice is $-0.669437(5)J$ per spin ([Sandvik](https://doi.org/10.1103/PhysRevB.56.11678)). This gives $C(1)=-0.4463$. The mean of the samples with $T<0.05$ is $-0.4463$.
- **Sampling errors.** At $T=0.046$ and all 36 distances, the statistical error, the difference between the two halves of the chains and the difference between two estimators are at most 6% of the error bar of the experiment. The change from 512 to 2,048 spins is at most 19% of it.
- **Stationary chains.** In the scan of 26 temperatures the convergence measure $\hat R$ of the chains is at most 1.031, and no chain contributes more than 0.675 of the variance of the eight means.
- **A new chain.** One of the 240 chains, repeated with the environment of this folder on another computer, gives $C(1)=-0.4466(11)$ at $T=0.046$ with 512 spins. The stored value for 2,048 spins is $-0.4459(4)$.
- **Directions.** The distances 5, $\sqrt{50}$ and $\sqrt{65}$ have two inequivalent displacements each. The theories average over all displacements with equal weights. With only one of the two, the numbers of distances within the error bar stay at 2 and 26.
- **Repulsion.** With $U=8.0$, 8.1 and 8.5 in the formula, the theory with virtual hops agrees at 26, 26 and 27 distances. The spin samples have $U=8.3$, which fixes $T/J$.
- **Bound.** `code/figure-reproduction/bound.py` verifies 380 matrices, and the check fails if the constants are smaller by 0.001 (`supplementary/bound.md`).

## Other temperatures

The table gives the number of distances within the error bar and the mean absolute difference. The published error interval of the temperature ends at 0.102.

| $T/t$ | Spins only, 36 distances | Virtual hops, 36 distances | Spins only, 26 distances | Virtual hops, 26 distances | Published simulation, 26 distances |
|---:|---:|---:|---:|---:|---:|
| 0.046 | 2, 0.043 | 26, 0.016 | 2, 0.039 | 17, 0.016 | 22, 0.009 |
| 0.1 | 8, 0.032 | 28, 0.015 | 5, 0.031 | 18, 0.017 | 17, 0.014 |
| 0.15 | 28, 0.013 | 8, 0.033 | 20, 0.014 | 5, 0.034 | 0, 0.048 |
| 0.25 | 0, 0.081 | 0, 0.092 | 0, 0.079 | 0, 0.093 | 0, 0.107 |

The simulation at $T=0.046$ is interpolated. At $T=0.1$ it is no longer clearly better than the theory with virtual hops. The published curve for $T=0$ agrees at 21 distances, with a mean absolute difference of 0.010.

## The published simulation

- **Repulsion.** The curves of Fig. 3d have $U=8$, whereas the experiment has 8.3. Extended Data Fig. 7 of the journal article and of version 2 on arXiv also contains $U=9$. According to a linear interpolation, going from 8 to 8.3 changes the correlations up to six sites by at most 0.006 at $T=0$ and 0.004 at $T=0.1$.
- **Boundaries.** The same figure has curves for 12 × 12 and 16 × 16 sites with open and periodic boundaries at $T=0.1$ and $U=8$. Up to three sites, the 16 × 16 simulation is above the theory with virtual hops at the same setting by 0.014 to 0.020 with open and by 0.015 to 0.023 with periodic boundaries. This difference is an error of the theory.
- **Edge.** The difference between the simulation with open boundaries and an infinite lattice estimates the effect of an edge at $T=0.1$ and $U=8$. For the infinite lattice we correct the simulation of 16 × 16 sites with periodic boundaries for its size, either with the change from 12 × 12 to 16 × 16 sites or with the change from 512 to 2,048 spins in the Heisenberg model. After adding this effect to both theories at $T=0.046$, the numbers of distances within the error bar are those of the table below. The numbers of distances change by up to 14. For 12 × 12 sites the second estimate even gives more distances with spins only (16) than with virtual hops (10). Nearest neighbours change by at most 0.0044, a third of the error bar, and distinguish the two theories in all cases. The experiment has about 340 sites and uses only pairs in the centre. The effect of its edge is therefore probably smaller than that of the 16 × 16 lattice.

| Edge | Distances | Spins only, without and with the edge | Virtual hops, without and with the edge |
|---|---:|---:|---:|
| 12 × 12 sites | 26 | 2, then 7 to 16 | 17, then 10 to 12 |
| 16 × 16 sites | 26 | 2, then 2 to 6 | 17, then 13 to 21 |

- **Lattice size.** At $T=0.1$ the correlations with spins only fall by 0.001, 0.003 and 0.010 from 512 to 2,048 spins at the distances 3, 5 and $\sqrt{80}$. The smaller lattice of the simulation without an edge therefore explains part of the rise in Fig. 3b at large distances, but little of the difference up to three sites.

## Limits

- **Temperature.** All theories use $T=0.046$, which comes from the published simulation. The moment that defines it contains 18 of the 36 distances, all of them among the 26 distances of the simulation. The agreement of the simulation at these distances is therefore not independent of the choice of temperature. The simulation could still have failed, because its moment is at most 0.169, the value at $T=0$.
- **Error bars.** The authors obtain the error bars by resampling 177 snapshots. The values at all distances come from the same snapshots. Therefore we give no chi-square and no probability.
- **Spin state.** The samples contain only the exchange $J=4t^2/U$. The next terms change the spin state by the relative order $(t/U)^2$, the same as the correction of the measured quantity.
- **Region.** The Methods of the paper and version 2 on arXiv state that the correlations are averaged over a region with a radius of five sites. The caption in the journal states three. The theories assume a homogeneous lattice, so this only matters for the bound.
- **Lattice of the experiment.** The atoms fill about 340 sites. The potential of the two sublattices differs by 0.75(3). The authors confirm with simulations that this does not change the relevant physics with one atom per site. Neither the edge nor this difference is in our theories.

## How the work was done

AI assistants (Claude) wrote the programs, ran them and wrote the text under the direction of the author. No human has checked the results independently.

The comparison began as a record of the [gaussianx](https://github.com/LionSR/gaussianx) library. On 22 December 2026 an instance of Claude that had not taken part in the work audited that record and passed it ([report](https://github.com/LionSR/gaussianx/pull/435#issuecomment-7932285452)). That report covers only the text that had changed. It takes over the verdict on the calculation from an [audit of 21 December](https://github.com/LionSR/gaussianx/blob/a097f8b82543826748cbfefbbfd6ff4d87f18d6e/benchmarks/hubbard_microscope/cooling/audit.md), for which the Monte Carlo chains were not repeated. The program `code/src/loops.jl` and all tables in `data/` except `published_simulations.csv` are the audited ones. The program `code/src/sample.py` was adapted to this folder. It has the same plan, seeds and averages as the audited one.

The report, the figures and the scripts in `code/figure-reproduction/` were rewritten for this folder. The published simulation as a third theory, the comparison at other temperatures, the comparison of open and periodic boundaries and the calculations for four and six sites are new. The old audits do not cover them. Another instance of Claude that did not write them audited this version on 24 December 2026 (`supplementary/audit.md`).
