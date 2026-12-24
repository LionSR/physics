# Data

Temperatures and energies are in units of the hopping $t$. The doping is negative for holes and positive for doublons. Panel names are those of arXiv:2612.33146v1.

| Table | Content | Made by |
|---|---|---|
| `measured.csv` | measured values of panels 2A to 2C, 3C to 3F, 4C, 4D, and the published temperatures (`S7B`) | read from the paper |
| `tensor_network.csv` | published lines and bands of the tensor network | read from the paper |
| `monte_carlo.csv` | published determinant Monte Carlo without regard to dopants | read from the paper |
| `plan.csv` | lattices, temperatures, chemical potentials, time steps and numbers of batches of the samples for thermal equilibrium | by hand |
| `points.csv` | correlation functions at every point of this plan, with errors | `code/src/reduce.py` |
| `trajectories.csv` | particle numbers, temperatures and numbers of runs for the mixture of Gaussian states | by hand |
| `unsigned.csv` | correlation functions of the mixture, with errors | `code/src/reduce.py --unsigned` |
| `exact-plan.csv`, `exact.csv` | plan and result of the comparison with exact diagonalization on 3 × 3 sites | `code/src/exact.py` |
| `temperatures.csv` | temperature of every setting of the experiment | `compare.py` |
| `comparison.csv` | one row for every measured value and theory | `compare.py` |
| `asymmetry.csv` | holes minus doublons at equal distance from half filling | `compare.py` |
| `temperature_scan.csv` | chi-square per point of every panel when all temperatures change by a common factor | `compare.py` |

`compare.py` is in `code/figure-reproduction/`.

## Columns that need explanation

- `comparison.csv`. `theory` is `signed` for thermal equilibrium (a sum of Gaussian operators with signs) and `unsigned` for the mixture of Gaussian states. `value`, `err_lo` and `err_hi` are measured, `prediction` is calculated and `residual` is prediction minus measurement. `mc_se` is the error of the prediction from the fit and from the temperature together. `finding` says whether the prediction lies `within` the published error bar or `outside`. It is `inconclusive` if the prediction is less certain than the measurement, which does not occur, and `no_prediction` for thermal equilibrium in panel 2A, which sets the temperature. `T` and `T_err` are the temperature of the setting. For panels 3C to 4D and for the mixture they come from the smooth curve. `cylinder` is the published tensor network at $T/t=0.25$. `task` is the same in all rows.
- The remaining columns of `comparison.csv` exist for thermal equilibrium only. An empty cell was not estimated.
  - `numerical_err` and `temperature_err` are the two parts of `mc_se`.
  - `fixed_number` is the effect of subtracting the background at a fixed number of dopants in the analysis region, as the published estimator does. It is included in the prediction.
  - `recombination` is the shift expected if 30 % of the virtual doublon–hole pairs recombine before the image. The paper gives this fraction. The shift is estimated for single dopants and is not included.
  - `fidelity` is the shift expected if the detection fidelity were 0.99 and not the 0.98 used in the paper. It is estimated for single holes and is not included.
  - `lattice_shift` and `second_shift` are the changes from 6 × 6 to 8 × 8 sites and from $t''=0$ to $-0.027t$.
- `points.csv`, `unsigned.csv`. `C2 x,y` is the spin correlation at the distance $(x,y)$ without regard to dopants. `longitudinal` and `transverse` are its parts along and perpendicular to $z$, which are equal in the thermal state. For a dopant (`hole` or `doublon`), `C3 square`, `C3 diamond`, `across`, `E split`, `C4 axial` and `C4 diagonal` are the quantities of panels 3C, 3D, 3E, 3F, 4C and 4D. `holes`, `doublons`, `axial pairs` and `diagonal pairs` are densities per site. `sign` is the mean sign of the weights. `halves` compares the first and the second half of the chains. It is the squared difference in units of its variance, averaged over all quantities, and lies near one for stationary chains.
- `plan.csv`. `second` is $t''$, `beta` is $1/T$, `mu` the chemical potential, `dt` the time step and `refresh` the imaginary time between two measurements. One batch has 72 chains.
- `temperatures.csv`. `T_without_second` is the temperature without $t''$, and `published` the one in the paper.
- `measured.csv`. `value_err` is the published error bar, and the mean of its two sides where they differ (`S7B`).
- `tensor_network.csv`. `curve` names the line or band and the kind of dopant, and `vertex` counts the points along it. The lines of panels 2A to 4D have $T/t=0.25$, and the bands reach from $T/t=0.20$ to 0.33. The curves in panels `S7C` to `S7E` for $T/t=1/3$ and 0.29 are interpolated in temperature, as in the paper.

## Origin of the measured and published values

The authors announce a release of their data for the time of publication. Until then these tables contain the positions of the markers, error bars and lines in the vector graphics of version 1 on arXiv, converted with the ticks of the axes. The reading error is far below the error bars. The figures of the paper are under the [arXiv non-exclusive licence](https://arxiv.org/licenses/nonexclusive-distrib/1.0/license.html). Our figures redraw the values in our own layout.
