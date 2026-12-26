# Figure, table and claim checks

Run from the folder of this reproduction after the setup in `environment/README.md`. Outputs go to `code/figure-reproduction/generated/`, which is not committed. Every command takes a few seconds.

## Figures and tables

| Item | File | Command | Input | Output | Status | Notes |
|---|---|---|---|---|---|---|
| Fig. 1 | `paper/fig1.png` | `.venv/bin/python code/figure-reproduction/fig01_bonds.py` | `data/comparison.csv` | `generated/fig1.png` | reproduced | byte-identical with the pinned packages |
| Fig. 2 | `paper/fig2.png` | `.venv/bin/python code/figure-reproduction/fig02_maps.py` | `data/measurements.csv`, `estimates.csv` | `generated/fig2.png` | reproduced | byte-identical with the pinned packages |
| Fig. 3 | `paper/fig3.png` | `.venv/bin/python code/figure-reproduction/fig03_structure_factor.py` | `data/published_cuts.csv`, `cuts.csv` | `generated/fig3.png` | reproduced | byte-identical with the pinned packages |
| Table 1 | in `paper/report.md` | `.venv/bin/python code/figure-reproduction/table01_deviations.py` | `data/comparison.csv` | `generated/table01_deviations.md` | reproduced | |
| Comparison | `data/comparison.csv` | `.venv/bin/python code/figure-reproduction/compare.py` | `data/measurements.csv`, `estimates.csv`, `cuts.csv` | `generated/comparison.csv` | reproduced | byte-identical, and the script tests that `data/cuts.csv` is the Fourier transform of `data/estimates.csv` |

## All numbers

`.venv/bin/python code/figure-reproduction/check_claims.py` recomputes the numbers of the report from `data/` and prints one line for each. It also tests the statements in words against limits. Expected last line: `all claims agree with the tables`.

`.venv/bin/python code/figure-reproduction/checks.py` prints the numbers of `supplementary/panels.md` and `supplementary/checks.md`, except those of the simulated maps, which come from the audit (`supplementary/audit.md`).

`.venv/bin/python code/figure-reproduction/ising_magnet.py` prints the numbers of the sections on the Ising magnet and on the size of the lattice in `supplementary/derivations.md`.

## Quick claim checks

| Claim | Where | Command | Expected | Evidence |
|---|---|---|---|---|
| Both versions of the mixture change the sign along the diagonal between the same two lattices as the experiment | Fig. 1 | `checks.py`, line "Sign change of (1, 1)" | at 0.644(0.014) in the experiment, 0.684 with a fixed axis and 0.658 in the averaged mixture, all between 0.57 and 0.75 | sampling of an approximation against the source data of the journal |
| The signs do not tell the two versions apart | Fig. 2 | `checks.py`, line "Signs without the axial neighbours" | 34 of 34 for both | the same |
| With a fixed axis the correlations near the square lattice are too strong | Fig. 2, Table 1 | `table01_deviations.py`, row of the map at 0.03 | mean deviation 0.1166, twice the mean size 0.0597 of the measured values | the same |
| The averaged mixture has about half of the correlation of axial neighbours | Fig. 1 | `check_claims.py`, lines "about half of the measured value" | ratios between 0.41 and 0.53 | the same |
| For the other pairs the averaged mixture is closer to the experiment | Table 1 | `table01_deviations.py`, rows of the maps | mean deviations 0.0129, 0.0113, 0.0053 and 0.0056, against 0.1166, 0.0109, 0.0131 and 0.0113 with a fixed axis | the same |
| Values within the error bars say little | Table 1 | `checks.py`, line "Within the error bar, without the axial neighbours" | 17, 32 and, without any correlation, 24 of 64 | the same |
| The height of the main peak is a weak test | Fig. 3 | `checks.py`, lines "Structure factor at 0.0265" | at M 5.126 in the experiment, 11.471 with a fixed axis and 4.490 in the averaged mixture | the points published in Fig. 2d |
| The published simulation follows the data more closely than the mixture | Fig. 3 | `checks.py`, lines "Mean absolute difference" | 0.109 and 0.037, against 0.854 and 0.116 with a fixed axis and 0.292 and 0.184 for the averaged mixture | the band published in Fig. 2d |
| The mixture with a fixed axis behaves like an Ising magnet | Results | `ising_magnet.py`, first table | factors between 0.778 and 0.871, deviations up to 0.0061 | exact solution on 8 x 8 sites, with one fitted number for each lattice |
| The excess of the averaged mixture at larger distances comes from the small lattice | Results | `ising_magnet.py`, last table | at (3,0) 0.0502 on 8 x 8 sites and 0.0349 on a large lattice, against 0.0413(31) in the experiment | estimate with the Ising magnet |

No blockers: all rows run from the shipped tables. The samples behind them are described in `code/src/README.md`.
