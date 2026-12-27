# Data

Temperatures and energies are in units of the hopping $t$, distances in sites. Panel names are those of the journal article. `ED` stands for Extended Data Fig.

| Table | Content | Made by |
|---|---|---|
| `measured.csv` | correlations of the six doped clouds, averaged over disks with a radius of 3, 4 and 5 sites, from Fig. 4 and ED3 | `code/src/workbook.py` |
| `warm.csv` | correlations of warmer atoms at two temperatures, from ED5 | `code/src/workbook.py` |
| `published_simulations.csv` | the two published simulations of the doped Hubbard model, from Fig. 4 and ED5 | `code/src/workbook.py` |
| `half_filling.csv` | published exact correlations without holes at zero temperature, 12 × 12 sites with an edge, from Fig. 3 | `code/src/workbook.py` |
| `diagrammatic.csv` | published series expansion for an infinite lattice at three temperatures, read from vector graphics | `code/src/figure_values.py` |
| `structure_factor.csv` | the same for the correlation summed over all distances | `code/src/figure_values.py` |
| `peps.csv` | tensor network at zero temperature, **preliminary** | see `code/src/README.md` |
| `pattern.csv` | doping and mean spin of every site for the three states of Fig. 3 of the report, **preliminary** | see `code/src/README.md` |
| `stripe_pairs.csv` | correlations of pairs on the same side and on opposite sides of a stripe for two of these states, **preliminary** | see `code/src/README.md` |
| `comparison.csv` | one row for every measured value of the smallest disk and two temperatures of the approximate simulation | `code/figure-reproduction/compare.py` |

## Columns that need explanation

- In all tables, `d2` is the squared distance, and correlations have their own sign, so they are negative between nearest neighbours. Only `comparison.csv` has the sign of Fig. 1 of the report.
- `measured.csv`. `dataset` and `shots` are the name of the cloud and its number of images in Extended Data Table 1. `region` is the radius of the disk. `singlon` is the measured share of sites with exactly one atom, before the correction for the camera. `doping` is the published doping. For the larger disks it is rounded to 0.001 and has no published error. `cell` is the cell of the workbook, with the letter of the panel.
- `warm.csv`. `T` is the temperature that the authors determined from the half-filled centre of the cloud. `density` is the number of atoms per site. The workbook has no errors for the distance √5 at $T=0.332$.
- `published_simulations.csv`. `method` is `CP-AFQMC` (constrained-path auxiliary-field Monte Carlo, called approximate in the report) or `DQMC` (determinant Monte Carlo, exact). `sites` is the number of sites. The boundaries are periodic and $U=8$. `singlon` is given where the authors use it to determine the doping.
- `half_filling.csv`. `value` and `error` are the correlation and its error, and `cell` is the cell of the workbook.
- `diagrammatic.csv`. `value` and `error` are the correlation and its error, and `doping_err` is the error of the doping. The boundaries are those of an infinite lattice and $U=8$. At $T=0.15$ there is only the distance √2, and `doping_err` is the range that the figure names.
- `structure_factor.csv`. The structure factor at the wave vector (`qx`, π) for $U=8$, with the normalization of the correlations. For `qx` equal to π it is the sum over all distances with alternating sign. The other wave vector is close to the one of the stripes that are expected at low temperature. The figure does not give its doping, and the text of the article names a doping of about 10%.
- `peps.csv`. One row for every state, region, observable and distance.
  - `start` is the arrangement of the holes from which the evolution started. `preparation` is `simple_update` for states after this evolution and `optimized` for states whose energy was lowered further.
  - `D` is the bond dimension. `chi` and `energy_chi` limit the error of the contraction for the correlations and for the energy. `energy_per_site` belongs to the whole lattice, with its standard error and its variance per site. It is empty where it was not calculated.
  - `region` names the average. `interior` stands for all sites that are at least one site (8 × 8) or three sites (12 × 12 and 16 × 16) away from the edge, and `all` for all sites. `center` are the inner 4 × 4 of 8 × 8 sites. `weighted` is the interior with weights that let every position relative to the regular stripes count equally. `sites` is the number of sites, and `doping` is that of the region.
  - `observable` is `spin` for the correlation averaged over all spin directions, `spin_static` for the part of it that comes from the mean spins of the two sites, and `singlon` or `doublon` for the share of sites with one or two atoms.
  - `err` is the standard error over independent Markov chains, whose number is `chains`. `spin_static` has no error. The averages over all sites of the three states with holes come from a separate sampling with 128 chains, without the shares `singlon` and `doublon`.
  - The two states without holes on 8 × 8 sites are not used in the report, because this folder has no exact correlations for this lattice.
- `pattern.csv`. `x` and `y` count columns and rows from zero. `doping` is one minus the mean number of atoms, and `spin` is the mean of $m_i$. The errors come from the independent chains.
- `stripe_pairs.csv`. `side` says whether the mean alternating spin has the same sign in the columns of the two sites. `share` is the share of these pairs among all pairs with this distance in the interior. `value` is the correlation as in `peps.csv`.
- `comparison.csv`. `error` is the published error of the correlation and `total_error` also contains the errors of the density and of the simulation. `prediction` is the approximate simulation at the doping of the cloud, and `residual` is prediction minus measurement.

## Origin of the measured and published values

The authors of the experiment released the values of their figures as source data of the journal article: M. Xu et al., [Nature **642**, 909 (2025)](https://doi.org/10.1038/s41586-025-09112-w), © The Author(s) 2025, under the licence [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/). Four tables contain numbers from four of the workbooks. They are quoted as facts for comparison. The authors were not involved. The figures of the paper are not reproduced here.

| Workbook | Figure | SHA-256 |
|---|---|---|
| `41586_2025_9112_MOESM2_ESM.xlsx` | Fig. 3 | `b0b31e29c6e58887396870852f7df38db978a6a6fc1e279428e2823d77560c6e` |
| `41586_2025_9112_MOESM3_ESM.xlsx` | Fig. 4 | `471bfae328d1b562bbab8a30e24e9949a4bdb2c64ae5e63acfadfd14a23cba9c` |
| `41586_2025_9112_MOESM6_ESM.xlsx` | ED3 | `b60954b3ed3f9e26a05382ac2325f676ff4c4f30ee27f662861cdc648bf94c52` |
| `41586_2025_9112_MOESM8_ESM.xlsx` | ED5 | `0b7487cfceefe96cc74797985d80137de32ad4c6a135b746e1afef984a10b58d` |

The workbooks are not part of this folder. They are linked at the end of the article, and PubMed Central distributes them with the open-access version ([PMC12221996](https://pmc.ncbi.nlm.nih.gov/articles/PMC12221996/)).

The series expansion is from B. Currie, J. Sturt and E. Kozik, *Numerical validation of an ultracold Hubbard quantum simulator*, [arXiv:2508.18041v2](https://arxiv.org/abs/2508.18041v2). The authors give no table. The coordinates of the error bars in four of their vector graphics contain the values. The files are in the [source of the article](https://arxiv.org/e-print/2508.18041v2). Two of them also show the six clouds, for which the same reading gives the released values to within 0.00001. Fig. 3b shows the correlation at the distance √2 against the temperature. Its points at $T=0.1$ and $T=0.25$ repeat Fig. 2, the second one interpolated to a doping of 10%, so we take only the point at $T=0.15$. The values are quoted as facts for comparison. The authors were not involved, and their figures are not reproduced here.

| File | Figure | SHA-256 |
|---|---|---|
| `d_1,0v4.pdf` | Fig. 1, distance 1 | `d11d2aa3973e4daba15b54a9dd4f8a606878d008f2fdb0c4839113e460abee1b` |
| `d_1,1v3.pdf` | Fig. 2, distance √2 | `10ad4b48940791fab61b7dd12e2f6106a5918efa56ecb4c309eb94af170ec9f3` |
| `both.pdf` | Fig. 3b, distance √2 against the temperature | `37b3aae35cad0fd943b43ae164320cebc852a33beeed95acfe082c8d66cc1402` |
| `S_q_temperature_dependence_v5.pdf` | Fig. 4, structure factor | `9fdbb58d025848b15e8b8933bf4521d4d5c95c56433a3941ef3cbd79266cd739` |

## Differences inside the source data

- The approximate simulation at $T=0.25$ appears in Fig. 4 and in ED5 with the same values, except at half filling. There the value of Fig. 4 at the distance √2 is 0.160(9) and that of ED5 is 0.1421(2). The exact simulation gives 0.142(1) next to half filling. We use ED5.
- The caption of ED5 names the temperature 0.23 for the first panel. The text of the article and the workbook say 0.25, which we use.
- Extended Data Table 1 gives a share of 0.744(7) for the cloud with the highest doping (DS8). The workbook has 0.731(9), which belongs to the plotted doping. We use the workbook.
