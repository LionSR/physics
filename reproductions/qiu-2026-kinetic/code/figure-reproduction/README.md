# Figure, table and claim checks

Run from the folder of this reproduction after the setup in `environment/README.md`. Outputs go to `code/figure-reproduction/generated/`, which is not committed. Every command takes a few seconds, except `checks.py` (10 s) and its search (30 s).

## Figures and tables

| Item | File | Command | Input | Output | Status | Notes |
|---|---|---|---|---|---|---|
| Fig. 1 | `paper/fig1.png` | `.venv/bin/python code/figure-reproduction/fig01_theories.py` | `data/comparison.csv`, `tensor_network.csv` | `generated/fig1.png` | reproduced | byte-identical with the pinned packages |
| Fig. 2 | `paper/fig2.png` | `.venv/bin/python code/figure-reproduction/fig02_difference.py` | `data/asymmetry.csv`, `comparison.csv` | `generated/fig2.png` | reproduced | byte-identical with the pinned packages |
| Fig. 3 | `paper/fig3.png` | `.venv/bin/python code/figure-reproduction/fig03_temperature.py` | `data/points.csv`, `temperatures.csv`, `tensor_network.csv`, `measured.csv` | `generated/fig3.png` | reproduced | byte-identical with the pinned packages |
| Table 1 | in `paper/report.md` | `.venv/bin/python code/figure-reproduction/table01_deviations.py` | `data/comparison.csv` | `generated/table01_deviations.md` | reproduced | |
| Predictions | `data/comparison.csv`, `temperatures.csv`, `asymmetry.csv`, `temperature_scan.csv` | `.venv/bin/python code/figure-reproduction/compare.py` | `data/points.csv`, `unsigned.csv`, `measured.csv`, `tensor_network.csv` | the same names in `generated/` | reproduced | byte-identical |

## All numbers

`.venv/bin/python code/figure-reproduction/check_claims.py` recomputes the numbers of the report from `data/` and prints one line for each. It also tests the statements in words against limits. Expected last line: `all claims agree with the tables`.

`.venv/bin/python code/figure-reproduction/checks.py` prints the numbers of `supplementary/checks.md`. `checks.py search 6` repeats the choice of the orders of the fit with 6 processes.

## Quick claim checks

| Claim | Where | Command | Expected | Evidence |
|---|---|---|---|---|
| Equilibrium explains the main trends | Fig. 1, Table 1 | `table01_deviations.py`, fourth number of each row | mean deviations two to four times the error bar | Monte Carlo against values read from the paper |
| Across a hole the experiment is more antiparallel | Fig. 1 (3E) | `check_claims.py`, lines "about twice the calculated one" and "next to half filling" | 1.8 on average, and 5.5 in the bin next to half filling | the same |
| Only a lower temperature brings two diagonal holes into agreement | Fig. 1 (4D) | `checks.py`, line "Deviation from the experiment, 4D" | for holes 0.030 at the temperature of the experiment, 0.011 at T/t = 0.25, 0.010 for the published curve | the same |
| All theories have the sign of the difference between holes and doublons | Fig. 2 | `check_claims.py`, line "All three theories have the measured sign" | smallest ratio of calculated and measured difference 0.028, so none is negative | the same, and an approximation for the mixture |
| The mixture has no antiparallel spins across a dopant | Fig. 1 (3E) | `check_claims.py`, line "The antiparallel spins across a dopant are absent" | lowest value -0.001 | sampling of the mixture |
| On the doublon side the experiment is warmer than published | Fig. 3 | `check_claims.py`, lines "40 to 60% higher" | ratios between 1.40 and 1.58 | two calculations on different lattices |
| The sampler is correct | Checks | `check_claims.py`, line "264 values" | chi-square of 1.1 per value | exact diagonalization on 3 x 3 sites |

No blockers: all rows run from the shipped tables. The samples behind them are described in `code/src/README.md`.
