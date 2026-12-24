# Data

Temperatures and energies are in units of the hopping $t$, distances in sites. Panel names are those of arXiv:2502.00095v2. `ED7` is Extended Data Fig. 7 of the journal article and of version 2 on arXiv.

| Table | Content | Made by |
|---|---|---|
| `source.csv` | measured values of Fig. 3c to 3f, and the published curve of the staggered moment against temperature | `code/src/workbook.py` |
| `published_simulations.csv` | published simulations of the Hubbard model with one atom per site, from Fig. 3d and ED7 | `code/src/workbook.py` |
| `spin.csv` | correlations of the Heisenberg model for all displacements up to ten sites at four temperatures | `code/src/sample.py` |
| `errors.csv` | numerical errors of the two theories that are calculated here, at every distance | `code/src/sample.py` |
| `thermometer.csv` | averages of the correlations at 26 temperatures, which give the staggered moment of both theories, with errors | `code/src/sample.py` |
| `comparison.csv` | one row for every measured value and each of the two theories | `code/figure-reproduction/compare.py` |

## Columns that need explanation

- `theory` is `heisenberg` for the Heisenberg model with spins only and `dressed` for the Heisenberg model with virtual hops.
- `source.csv`. `cell` is the cell of the workbook. `x` is the distance, the position along the cut or the temperature, `d2` the squared distance, and `err_lo` and `err_hi` are the error bar. `curve_x` is the distance of the published curves, and it is empty where they have no point. `series` names the quantity:
  - `on_site` is the correlation of a site with itself, which is the share of the sites with one atom (Fig. 3c).
  - `map_axial_mean` and `map_staggered_moment` are averages over the map of Fig. 3c. We calculated them to compare the panels with each other.
  - `radial` is the correlation against distance (Fig. 3d), with the sign of Fig. 1 of the report.
  - `peak` and `cut` are the structure factor at $(\pi,\pi)$ and along the diagonal of the map (Fig. 3e).
  - `calibration` is the published moment against temperature at $U=8.3$. `moment` and `temperature` are the results for the experiment (Fig. 3f).
- `published_simulations.csv`. `method` is `AFQMC` (auxiliary-field Monte Carlo for the ground state) or `DQMC` (determinant Monte Carlo). `sites` is the number of sites and `boundary` their boundary condition. In panel a of the workbook of ED7, the values for 12 × 12 sites stand beside the distances for 16 × 16 sites. They belong to the 26 distances of Fig. 3d, as the published graphics show, and the table contains these. `value` has the sign of Fig. 1 of the report. `error` is the statistical error, where it was published.
- `spin.csv`. `C` is the correlation with its own sign, so it is negative for neighbours of opposite spin. The displacements have $d_x\ge d_y\ge0$. The others follow from symmetry.
- `errors.csv`. `mc_se` is the standard error of eight chains. `shift` is the second half of the chains minus the first half. `direct` is the plain average of the products of two spins minus the average over the flips of loops, which is less noisy and is used everywhere else. `size` is the result for 2,048 spins minus that for 512 spins. The last three have the sign of `C`.
- `thermometer.csv`. `moment`, `shifted` and `nearest` are the averages $M$, $M'$ and $C(1)$ of `supplementary/virtual_hops.md`. For each theory, `se`, `shift` and `direct` describe the errors of the squared moment as in `errors.csv`. `rhat` compares the chains with each other and lies near one if they agree. `share` is the largest contribution of one chain to the variance of the eight means.
- `comparison.csv`. `value`, `err_lo` and `err_hi` are measured, `prediction` is calculated and `residual` is prediction minus measurement. `raw_value` and `raw_prediction` are the same numbers with the sign of `C`. `finding` says whether the prediction lies `within` the published error bar or `outside`. It is `inconclusive` for the staggered moment, because the moment sets the temperature. `task` is the same in all rows.

## Origin of the measured and published values

The authors released the values of their figures as source data of the journal article: M. Xu et al., [Nature **642**, 909 (2025)](https://doi.org/10.1038/s41586-025-09112-w), © The Author(s) 2025, under the licence [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/). `source.csv` and `published_simulations.csv` contain numbers from two of the workbooks. They are quoted as facts for comparison. The authors were not involved. The figures of the paper are not reproduced here.

| Workbook | Figure | SHA-256 |
|---|---|---|
| [41586_2025_9112_MOESM2_ESM.xlsx](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-025-09112-w/MediaObjects/41586_2025_9112_MOESM2_ESM.xlsx) | Fig. 3 | `b0b31e29c6e58887396870852f7df38db978a6a6fc1e279428e2823d77560c6e` |
| [41586_2025_9112_MOESM10_ESM.xlsx](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-025-09112-w/MediaObjects/41586_2025_9112_MOESM10_ESM.xlsx) | ED7 | `7883ac09d9b8162d95ad015db6d9e1b6cafb47f2086b6b65b66fec34575b7f91` |

The workbooks are not part of this folder. PubMed Central distributes the same files with the open-access version of the article ([PMC12221996](https://pmc.ncbi.nlm.nih.gov/articles/PMC12221996/)).
