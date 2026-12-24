# Data

Energies and temperatures are in units of the larger axial hopping $t$. Panel names are those of arXiv:2212.13983v2.

| Table | Content | Made by |
|---|---|---|
| `measurements.csv` | measured maps (panel 2a) and averages over bonds (panel 2b) at half filling, with errors | `code/src/measurements.py` |
| `published_cuts.csv` | structure factors in Fig. 2d of the paper, measured and simulated | `code/src/figure2d.py` |
| `estimates.csv` | spin correlations of both versions of the mixture on 8 × 8 sites, with statistical errors | `code/src/sample.py` |
| `cuts.csv` | structure factors of both versions along the line of Fig. 3 | `code/src/sample.py` |
| `comparison.csv` | one row for every measured value and version of the mixture | `code/figure-reproduction/compare.py` |

## Columns that need explanation

- `tp`, `U` and `T` are $t'/t$, $U/t$ and $T/t$. `U` and `T` are the central values of the paper.
- `theory` is `longitudinal` for the mixture with a fixed spin axis along the measured component, and `rotated` for the averaged mixture.
- `dx` and `dy` are the displacement $\mathbf d$ between two sites, with the hopping $t'$ along (1,1). `measurements.csv` lists one of two opposite displacements, because they are the same measurement. `estimates.csv` lists one displacement for all that are equivalent by inversion and by exchange of the two axes, the symmetries of the lattice with one hopping diagonal. At the displacement (0,0) the value is the fraction of singly occupied sites.
- `row`, `inverse_row` and `column` give the position of a measured value in the file of the journal. They count from one and include the two header lines. `inverse_row` is the line of the opposite displacement, which is empty for the averages over bonds. The source uses other axes. Its displacement $(i,j)$ is $(-j,i)$ here.
- `measurements.csv` contains the 19 values that Fig. 2a of the paper shows for each lattice. For the first and the last lattice it also contains the larger displacements that the structure factor needs, up to 8 and 5 sites along each axis.
- `published_cuts.csv`. `z` is explained below. `value` and `error` are the measured points and their error bars. `simulation_low` and `simulation_high` are the edges of the band of determinant quantum Monte Carlo. All numbers were read from the vector graphics and rounded to four decimals.
- `prediction` is the calculated value and `mc_se` its statistical error, which comes from the scatter of the 24 independent chains (`chains`). `max_rhat` is the largest split $\hat R$ of all quantities on this lattice, and one means that the chains agree. `spin_explored` says whether the chains have visited unequal numbers of up and down spins.
- `cuts.csv`. `z` is the position on the line from Γ over K, M and K′ to Γ, from 0 to 1. K, M and K′ lie at 1/3, 1/2 and 2/3. The errors take into account that the correlations of one chain fluctuate together.
- `comparison.csv`. `value`, `err_lo` and `err_hi` are measured, and `residual` is prediction minus measurement. `finding` says whether the prediction lies `within` the published error bar or `outside`. It is `inconclusive` if the chains fail one of their tests or if the calculation is less certain than the measurement. This does not occur, so `reason` is empty. `id` names the measured value, and `task` is the same in all rows.

## Origin of the measured values

The values are those of the table "Source Data Fig. 2" of the [journal article](https://doi.org/10.1038/s41586-023-06280-5), Nature **620**, 971 (2023). The [file](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-023-06280-5/MediaObjects/41586_2023_6280_MOESM1_ESM.csv) has the SHA-256 checksum `835da921c6e78fbcb517be7994e0badbdc0e20bb82056866279027a90bd7a337`. The errors are one standard error of the mean. We know of no separate licence for this file, and it is not part of this folder. The table here quotes the numbers that the comparison needs as facts. Our figures draw them in our own layout.

`published_cuts.csv` comes from the file `fig2_v2.12.pdf` in the [source of arXiv:2212.13983v2](https://arxiv.org/e-print/2212.13983v2), with the SHA-256 checksum `3124d0e227ec178ca2130799800f8dbc5f8d11fe8765798ec54cdbdea6bd80df`. The measured points in it follow from `measurements.csv` (see `supplementary/checks.md`).

According to the record from which this comparison comes, the file of the journal also contains the determinant quantum Monte Carlo of the paper for the averages over bonds, in two blocks for two temperatures. The numbers of the two blocks are identical, so it is not clear to which temperature they belong. The comparison does not use them.
