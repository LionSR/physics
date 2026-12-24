# Data

Temperatures `T` and energies are in units of the hopping t. U = 11.2 unless a column says otherwise. C2(1), C2(sqrt2) and C2(2) are the connected correlations of 2S^z at these distances, averaged over the lattice. Next to a dopant, `square bond` is the pair of spins at (1,0) and (1,1) from the dopant, `diamond bond` the pair at (1,0) and (0,1), both minus their mean over the lattice, and `across` the pair at (1,0) and (-1,0). An error of 0 means that no sampling was involved.

| Table | Content | Made by | Used by |
|---|---|---|---|
| `comparison.csv` | experiment, sum with signs (`signed`) and positive mixture (`unsigned`) for all settings | reproduction record, see below | Fig. 2(a) |
| `half_filling.csv` | superposition of determinants without dopants on 12 to 64 sites, with reference values | `collect.py` | Fig. 2(b) |
| `dopants_twelve_sites.csv` | exact averages and three superpositions on 12 sites with 10 to 12 electrons | `collect.py` | Table I |
| `no_doublons.csv` | exact correlations on 12 sites without dopants, over all states and over states without doublons | `collect.py` | Fig. 2(b) |
| `windows.csv` | spins sampled from additive window weights, exact or from superpositions with one (`exchange`) or up to two (`double`) exchanges | `window_sampling.py` | Fig. 2(b) |
| `one_determinant.csv` | hopping energy of one Gaussian state in the frame of the hole for 2000 random spin states per row, and log2 of its average over all spin states | `one_determinant.py` | Methods |
| `second_order.csv` | one hole on 8 sites at T = t/4 in the Hubbard model and to second order in the hopping | `second_order.py` | `supplementary/limitations.md` |
| `truncated.csv` | one hole on 12 and 16 sites with a limited number of hops and exchanges | `tables.py` | `supplementary/limitations.md` |
| `boundaries.csv` | exact correlations with one hole on 12 to 20 sites, on the `periodic` torus and as the `mean` over periodic and antiperiodic boundaries | `boundaries.py` | Fig. 2(c, d), Table I |
| `clusters.csv` | exact weight of the spins with the hole at rest, times a factor for its motion in an open cluster (Fig. 2c), and exact sums (`exact`) on 12 and 16 sites | `tables.py` | Fig. 2(c), Table I |
| `local_weights.csv` | Eq. (2) with one hole on 16 and 20 sites (exact sum) and on 64 and 144 sites (Monte Carlo) | `local_weights.py` | Fig. 2(d), Table I |

`check_claims.py` reads all of them.

## Columns that need explanation

- `comparison.csv`: `value`, `err_lo`, `err_hi` are measured, `prediction` and `mc_se` are calculated with their statistical error, and `cylinder` is the tensor-network curve published with the experiment. The panel names in `observable` are those of the experiment, and `id` counts the points of a panel. `T` is the temperature at which the sum with signs gives the measured C2(1) of the setting, with its error `T_err`. The points of panels 3 and 4, which contain several settings, and all rows of the positive mixture use a smooth curve through these temperatures. Panel 2A fixes T, so its signed rows have no prediction (`finding` is `no_prediction`). For all others `finding` says whether the prediction lies within the published error bar, and `residual` is prediction minus measurement. `numerical_err` and `temperature_err` are the two parts of `mc_se`. `fixed_number`, `recombination`, `fidelity`, `lattice_shift` and `second_shift` are the sizes of corrections that the reproduction record explains. `task` is the same in all rows.
- `half_filling.csv`: `state` is the superposition of ten snapshots of the Gaussian path (`imaginary times`), or the same with one state from every path that starts with two neighbouring spins exchanged (`single exchanges`). `reference` is exact on 12 sites and the sum with signs on 16 to 64 sites. On 16 and 36 sites its time step is extrapolated to zero. On 64 sites it is corrected by the extrapolation on 36 sites. At T = t/4 the reference on 64 sites also has a hopping of -0.027 over two sites along the axes, called second-neighbour hopping in `reference_source`. In a separate run on 36 sites, which is not part of this folder, it changes C2(1) by 0.0001. `effective_samples` is the effective number of initial states after reweighting. On 36 and 64 sites it falls below 50, down to 2, for several rows above T = t/4, which are not reliable. The paper uses the rows `single exchanges` at T = t/4, where it is at least 471.
- `dopants_twelve_sites.csv`: the columns `imaginary times`, `single exchanges` and `exchanges and hops` are the superposition of ten snapshots, with states that start with one exchange, and also with states that start with one hop of a dopant. `exact_without_doublons` was computed for one hole (11 electrons) only.
- `one_determinant.csv`: `nonzero_hopping` and `nonzero_derivative` count the configurations in which the hopping energy of a determinant, or its derivative with respect to a rotation of occupied into empty orbitals of the same spin, does not vanish.
- `truncated.csv`: `limits` 2,1 means at most two hops and one exchange, and `all` no limit. `reach` is the mean number of states that an initial state can reach. `deviation` is the difference from the rows `all`, which use the same initial states. On 16 sites these are a random share in the largest sectors, and the resulting error was not estimated.
- `boundaries.csv`: the `mean` weights the four combinations of boundaries with their partition functions. This removes all paths of the hole that cross a border of the torus an odd number of times. The values come from random vectors, at least 96 in every sector on 20 sites, with errors from the bootstrap.
- `clusters.csv`, `local_weights.csv`: `cross` is the cluster with 5 sites, `square` the one with 3 x 3 sites, `diamond` the one with 13 sites, and `pinned` has the hole at rest.

## Origin of the experimental values

`comparison.csv` is an unchanged copy from the reproduction record of [arXiv:2612.33146v1](https://arxiv.org/abs/2612.33146v1) in [gaussianx](https://github.com/LionSR/gaussianx/pull/467) (folder `benchmarks/hubbard_microscope/kinetic_magnetism`, commit `d5a99989`). The measured values were read from the vector graphics of the paper, because the authors announce a release of their data only upon publication. The reading error is far below the error bars. The figure needs only the copy in this folder. The original is at

```sh
curl -L -O https://raw.githubusercontent.com/LionSR/gaussianx/d5a999892cd48de47376e9411d753cd4fed4e153/benchmarks/hubbard_microscope/kinetic_magnetism/comparison.csv
```

The same record contains the programs for the sum with signs and for the positive mixture, and an independent audit by an AI system.
