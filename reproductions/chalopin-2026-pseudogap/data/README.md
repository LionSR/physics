# Data

Temperatures and energies are in units of the hopping $t$. The doping is negative for holes and positive for doublons.

| Table | Content | Made by |
|---|---|---|
| `measurements.csv` | measured correlations of all 119 data sets at the five shortest distances, and at all distances up to $\sqrt{53}$ for the eight data sets in Fig. 2a of the paper | `measurements.py` from the data release |
| `published_fit.csv` | Monte Carlo result that the authors fitted to every data set, against the distance | copied from the data release |
| `mesh.csv` | 228 temperatures at which the steps of the single determinants in imaginary time end, among them all 119 measured ones | kept from the original calculation |
| `canonical.csv.gz` | weights and correlations of the four calculations for every temperature and number of atoms on twelve sites | `code/src/sectors.py` |
| `predictions.csv` | calculated correlations at the temperature and doping of every measurement | `compare.py` |
| `comparison.csv` | one row for every measured value and theory | `compare.py` |
| `summary.csv` | mean deviations over both distances together | `compare.py` |
| `bounds.csv` | weighted sum of the five shortest correlations for every data set | `bound.py` |

`measurements.py`, `compare.py` and `bound.py` are in `code/figure-reproduction/`.

## Columns that need explanation

- **Names of the theories.** `ed` is the exact solution, `exchange` the spin-projected superpositions, `real20` the real-time superpositions, and `tdvp` the single determinants.
- `measurements.csv`. `row` is the line in the released file, counted with its header. `ssFlip` is the released correlation without the alternating sign, and `err_ssFlip` its error. `d2` is the squared distance, and `value` is the correlation $C(\mathbf d)$ with its sign, $(-1)^{d2}$ times `ssFlip`. `err_T` and `err_delta` are the published errors of the temperature and the doping. A data set is identified by its temperature. The name in `id` contains the displacement for the four shortest distances (`c10`, `c11`, `c20`, `c21`) and `c2` for all others.
- `published_fit.csv`. `x` is the distance in steps of 0.1, `qmc` the correlation without the alternating sign and `err_qmc` its error. Between the distances of the lattice the values lie on straight lines.
- `canonical.csv.gz`. `particles` is the number of atoms $N$ from 0 to 24 and `log_z` the natural logarithm of the weight $Z_N$. `c10` and `c11` are $C(1)$ and $C(\sqrt2)$ for this number of atoms.
- `predictions.csv`. `id` and `row` refer to `measurements.csv`.
- `comparison.csv`. `value`, `err_lo` and `err_hi` are measured, `prediction` is calculated, and `residual` is prediction minus measurement. `finding` says whether the prediction lies `within` the published error bar or `outside`. In `observable`, axial neighbours are the nearest neighbours. `mc_se` and `reason` are empty, because the calculations have no statistical error and every measurement has a prediction. `task` is the same in all rows.
- `summary.csv`. `mae` and `mae_to_ed` are the mean absolute deviations from the experiment and from the exact solution, and `within` is the number of predictions within the error bars.
- `bounds.csv`. `first_row` is the line of the first measurement of the data set in the released file. `B` is the weighted sum, `width` the weighted sum of the five error bars, and `upper` is `B` plus `width`. `below_bound` says whether `upper` lies below $-1/3$.

## Origin of the measured and published values

The authors released their data in the repository Edmond of the Max Planck Society, [doi:10.17617/3.QRVUYR](https://doi.org/10.17617/3.QRVUYR), version 1.0, under the [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) licence. We use two files of this release:

| File | SHA-256 |
|---|---|
| [rectifiedSpinCorrelations.csv](https://edmond.mpg.de/api/access/datafile/334585?format=original) | `6ac0ad8d810f260feeadc61a7a9af13ea5958b319a7ff49d63e1d9017ee063a9` |
| [rectifiedSpinCorrelations_QMC.csv](https://edmond.mpg.de/api/access/datafile/334576?format=original) | `352c89a6cf9f095b6f8a257d075c3ce3135975886efc65deb007c240b04bce87` |

The [column descriptions](https://edmond.mpg.de/api/access/datafile/334588?format=original) of the release name both files as the source of Figs. 2 and S6 of the paper. `code/figure-reproduction/measurements.py` extracts `measurements.csv` from the first file. `published_fit.csv` is the second file without a change.

For five data sets with holes, the temperature printed in Fig. S6 of the paper differs from that of the release by more than two released errors, although the correlations are the same. The figure has $T/t=0.20(2)$, 0.24(3), 0.238(4), 0.2585(7) and 0.2394(4), and the release 0.1905(32), 0.194(13), 0.2247(27), 0.2386(6) and 0.2474(8). In 18 other data sets the difference is about one error or less. We use the release. With the printed temperatures, the mean deviations in Table 1 of the report change by at most 0.0011 (`supplementary/audit.md`). The figures of the paper are not part of this folder.
