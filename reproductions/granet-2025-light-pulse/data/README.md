# Data

Correlations and densities are per site, and times are in units of $1/t$. Figure and table numbers with S are those of arXiv:2511.02125v3.

| Table | Content | Made by |
|---|---|---|
| `measured.csv` | averages over the released shots with standard errors, mitigated values of Fig. S19 and Table S4, and the energy of the prepared state | `extract.py` |
| `pair_map.csv` | released pair correlation of Fig. 1(g) for every displacement | `extract.py` |
| `angles.csv` | angles of the gates in the released program for the half-filled lattice | `extract.py` |
| `published_exact.csv` | exact value in Fig. S22(a) for the 4 × 4 lattice | `extract.py` |
| `published_steps.csv` | exact values in Fig. S24 for the 4 × 4 lattice, from before the pulse to one step after it | `extract.py` |
| `circuits.csv` | averages for all calculated circuits after every time step, on both lattices of 16 sites | `run.py` |
| `displacements.csv` | calculated pair correlation for every displacement | `run.py` |
| `prepared.csv` | norm, energy and correlations of the prepared state for each choice of the boundaries | `run.py` |
| `quspin_check.csv` | comparison with QuSpin on eight sites | `check_quspin.py` |
| `size_check.csv` | averages on 16 and 20 sites, without the last spin rotation of the preparation | two programs that are not in this folder, see below |
| `pairing.csv`, `distance.csv`, `direction.csv` | one row for every measured value and calculation | `compare.py` |
| `noise.csv` | estimate of the noise with one parameter | `compare.py` |

`compare.py` is in `code/figure-reproduction/`, and the other programs are in `code/src/`.

## Columns that need explanation

- `stage` in the measured tables is the time of the measurement: `before` the pulse, directly after it (`pulse`), and one and two steps later (`relax1`, `relax2`). `horizontal` is directly after the pulse with the field along $x$. All other rows have the field along the diagonal. `shots` is the number of repetitions, and it is empty for values that the paper prints.
- `observable` in `measured.csv` and `circuits.csv`. `staggered` is the staggered sum and `doublons` the doublon density. `eta` is the strength $e$ of η pairing. `distance1`, `distance2` and `beyond` are the parts of the staggered sum from nearest neighbours, from sites at distance two in bonds, and from distances beyond two. `larger` in `measured.csv` is the sum of the last two, from the shots with its own error. `bond_x` and `bond_y` are the pair correlations $P(1,0)$ and $P(0,1)$. The ending `_mitigated` marks the values corrected for noise.
- `circuit` in the calculated tables names the field and the number of time steps in the pulse. `light` has the field along the diagonal, `horizontal` along $x$, and `dark` no field. `flipped` is `light` with the opposite sign of the hopping after the pulse. `light-2` is the circuit that the device ran. The same number of steps follows after the pulse, except for `horizontal`.
- `cluster` is `4x4` for the lattice with the periods $(4,0)$ and $(0,4)$ and `tilted` for the one with $(4,2)$ and $(0,4)$. `20 sites` in `size_check.csv` has the periods $(4,2)$ and $(-2,4)$. `step` counts the time steps.
- `boundaries` in `displacements.csv` is `all` for the average over the four combinations of periodic and antiperiodic boundaries. It is `periodic` for periodic boundaries only, which the published exact values have. These rows belong to `light-2`, from before the pulse to one step after it. The displacement $(x,y)$ is the shortest one to the given site. The table contains the circuits `light-2`, `dark-2`, `light-12`, `horizontal-2` and `horizontal-12` at the four measured times.
- `twist_1` and `twist_2` are 1 for periodic and $-1$ for antiperiodic boundaries along the two periods.
- `pairing.csv`, `distance.csv`, `direction.csv`. `theory` is `light` for the exact circuit, `dark` for the circuit without light and `small` for the pulse in 12 steps. `value`, `err_lo` and `err_hi` are measured, `prediction` is calculated. `mc_se` is the numerical error of the prediction, the difference of the two lattices. For the pulse in 12 steps it is the larger one of this difference and the change in 24 steps. `finding` says whether the prediction lies `within` the published error bar or `outside`. It is `inconclusive` with the reason `not_run` for the two circuits that the device did not run. The reason `cluster_size`, for a numerical error larger than the error bar, does not occur. `task` is the same in all rows of a table.
- `noise.csv`. `fraction` is the common fraction by which the noise moves the doublon density and the strength of η pairing towards 1/4. The measured doublon density determines it. `staggered_estimate` is the staggered sum that follows.
- `quspin_check.csv`. `pair_0_0`, `pair_1_0` and `pair_1_1` are values of $P(x,y)$ from QuSpin. `max_difference` is the largest difference between the two programs over all displacements.
- `angles.csv`. The names of the angles are explained in `supplementary/checks.md`. The angle `xx` is zero, so the corresponding gate does nothing and `circuit.py` leaves it out.

`size_check.csv` comes from two programs that are not part of this folder. The values for 16 sites come from the independent audit. The program for 20 sites omits the last spin rotation of the preparation, so all values in this table are without it. In five test runs on 16 sites, each for one number of up electrons, the functions of `circuit.py` without this rotation agree with the audit within $1.1\times10^{-6}$.

## Origin of the measured and published values

The raw values come from the record [10.5281/zenodo.17483197](https://doi.org/10.5281/zenodo.17483197), *Supporting Data for the publication Superconducting pairing correlations on a trapped-ion quantum computer*, published on 5 November 2025 under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The record has no version label. `extract.py` checks the MD5 sums of the files and reads the programs of the authors as text, without running them.

| File of the record | MD5 | Used for |
|---|---|---|
| generating_code.zip | 923c32312d1d060469d67537c34c4fa7 | gates and angles |
| guppy_circuits.zip | f2bb9e10faa878ff92cd3a519a89e2a6 | angles of the programs that were sent to the device |
| shots_and_analysis.zip | 77e15a4682627facb54f9e68ca62a814 | raw averages and errors |
| csv_files.zip | 852a16e66ee698abc4210496e9a0d894 | pair correlation of Fig. 1(g), energy |

The record contains neither the mitigated values nor the exact ones. We read the mitigated staggered sums from the vector graphics of Fig. S19 and the exact values from those of Figs. S22(a) and S24, in the [HTML version](https://arxiv.org/html/2511.02125v3) of the paper. The scale of Fig. S19 is checked with the raw values in the same figure, which agree with the shots within $10^{-4}$. The mitigated staggered sums are 36/35 of those that the method of the authors gives for the released shots in the normalization of the raw values (see `supplementary/checks.md`). We keep the published numbers. The mitigated doublon densities are the numbers of Table S4. The figures of the paper are under the [arXiv non-exclusive licence](https://arxiv.org/licenses/nonexclusive-distrib/1.0/license.html). Our figures redraw the values in our own layout.
