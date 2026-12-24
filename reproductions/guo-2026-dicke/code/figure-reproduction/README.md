# Figure, table and claim checks

Run from the folder of this reproduction after the setup in `environment/README.md`. Outputs go to `code/figure-reproduction/generated/`, which is not committed. Every command takes a few seconds and does not need gaussianx.

## Figures and tables

| Item | File | Command | Input | Output | Status | Notes |
|---|---|---|---|---|---|---|
| Fig. 1 | `paper/fig1.png` | `.venv/bin/python code/figure-reproduction/fig01_couplings.py` | `data/calibration60.csv` | `generated/fig1.png` | reproduced | byte-identical with the pinned packages |
| Fig. 2 | `paper/fig2.png` | `.venv/bin/python code/figure-reproduction/fig02_spin.py` | `data/reference.csv`, `echo.csv`, `explicit.csv`, `individual/` | `generated/fig2.png` | reproduced | byte-identical with the pinned packages |
| Fig. 3 | `paper/fig3.png` | `.venv/bin/python code/figure-reproduction/fig03_total_spin.py` | `data/reference.csv`, `echo.csv`, `explicit.csv`, `individual/` | `generated/fig3.png` | reproduced | byte-identical with the pinned packages |
| Fig. 4 | `paper/fig4.png` | `.venv/bin/python code/figure-reproduction/fig04_second.py` | `data/second60.csv`, `individual/`, `fitted_curves.csv` | `generated/fig4.png` | reproduced | byte-identical with the pinned packages |
| Fig. 5 | `paper/fig5.png` | `.venv/bin/python code/figure-reproduction/fig05_inputs.py` | `data/reference.csv`, `explicit.csv` | `generated/fig5.png` | reproduced | byte-identical with the pinned packages |
| Table 1 | in `paper/report.md` | `.venv/bin/python code/figure-reproduction/table01_deviations.py` | `data/reference.csv`, `echo.csv`, `explicit.csv`, `individual/` | `generated/table01_deviations.md` | reproduced | |
| Table 2 | in `paper/report.md` | `.venv/bin/python code/figure-reproduction/table02_adjusted.py` | `data/reference.csv`, `second60.csv`, `explicit.csv`, `individual/`, `fits.csv`, `fitted_curves.csv` | `generated/table02_adjusted.md` | reproduced | |
| Comparison | `data/scores.csv`, `individual/scores.csv`, `guo-fig8.csv`, `guo-fig1g.csv` | `.venv/bin/python code/figure-reproduction/compare.py` | `data/reference.csv`, `echo.csv`, `explicit.csv`, `individual/` | the same names in `generated/` | reproduced | byte-identical |

## All numbers

`.venv/bin/python code/figure-reproduction/check_claims.py` recomputes the numbers of the report from `data/` and prints one line for each. It also tests the statements in words against limits. Expected last line: `all claims agree with the tables`.

`.venv/bin/python code/figure-reproduction/checks.py` prints the numbers of `supplementary/checks.md` and `supplementary/panels.md`.

## Quick claim checks

| Claim | Where | Command | Expected | Evidence |
|---|---|---|---|---|
| Equal couplings miss the return of the spins | Fig. 2, Table 1 | `check_claims.py`, line "still strongly tilted at the end" | -0.71 or lower at 4 ms in every calculation with equal couplings, measured -0.02 and -0.19 | exact and approximate calculations against released values |
| With two groups the mean spin returns | Table 1 | `table01_deviations.py`, rows of the z component | the mean deviation falls from 0.366 to 0.093 and from 0.225 to 0.043 | the same |
| The total spin falls because the two halves point in different directions | Fig. 3 | `checks.py`, lines "Two halves, printed" | angles of 65 and 136 degrees at 4 ms. The directions alone give the total spin within 0.041 | exact calculation of the model, not a measurement |
| Individual couplings do not remove the deviations | Table 1 | `check_claims.py`, lines "about five error bars remain" | averages between 4.7 and 5.0 error bars for three assumptions about the phases | matrix product states with couplings read from a figure |
| The approximate treatment of the vibration is not the reason | Checks | `checks.py`, lines "Gaussian minus explicit oscillator" | changes of at most 0.04 with unequal couplings | exact calculation for both initial states and all 17 times |
| At 4 ms from -y the exact total spin stays below the measured one | Fig. 3 | `check_claims.py`, line "it gives a total spin of 0.280" | 0.2805 against 0.5965 | two independent exact programs |
| Other constants remove much of the deviation of the second measurement, but little of the first | Table 2 | `table02_adjusted.py`, rows "Individual couplings" and "adjusted: constants" | from 8.2 to 4.7 error bars, and 5.0 in both rows | random trajectories, three inputs fitted to each measurement |
| Both measurements come much closer if field, coupling strength and detuning also fluctuate and the couplings differ less | Fig. 4, Table 2 | `check_claims.py`, line "The fits then choose" | 43 to 62% of the calibrated differences | seven inputs fitted to the data, so a hint and no confirmation |
| The published curves use unrounded inputs and phases of the opposite sign | Fig. 5 | `check_claims.py`, line "within about 0.01 after three changes" | largest distance 0.0102, but 0.2564 with the printed inputs | exact calculation against the released curves |

No blockers: all rows run from the shipped tables. The programs behind the tables are described in `code/src/README.md`.
