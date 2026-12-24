# Figure, table and claim checks

Run from the folder of this reproduction after the setup in `environment/README.md`. Outputs go to `code/figure-reproduction/generated/`, which is not committed. Every command takes a few seconds and needs neither gaussianx nor Julia.

## Figures and tables

| Item | File | Command | Input | Output | Status | Notes |
|---|---|---|---|---|---|---|
| Fig. 1 | `paper/fig1.png` | `.venv/bin/python code/figure-reproduction/fig01_correlations.py` | `data/source.csv`, `spin.csv`, `published_simulations.csv` | `generated/fig1.png` | reproduced | byte-identical with the pinned packages |
| Fig. 2 | `paper/fig2.png` | `.venv/bin/python code/figure-reproduction/fig02_temperature.py` | `data/source.csv`, `thermometer.csv`, `spin.csv`, `published_simulations.csv` | `generated/fig2.png` | reproduced | byte-identical with the pinned packages |
| Fig. 3 | `paper/fig3.png` | `.venv/bin/python code/figure-reproduction/fig03_boundaries.py` | `data/spin.csv`, `published_simulations.csv` | `generated/fig3.png` | reproduced | byte-identical with the pinned packages |
| Table 1 | in `paper/report.md` | `.venv/bin/python code/figure-reproduction/table01_scores.py` | `data/source.csv`, `spin.csv`, `published_simulations.csv` | `generated/table01_scores.md` | reproduced | |
| Predictions | `data/comparison.csv` | `.venv/bin/python code/figure-reproduction/compare.py` | `data/source.csv`, `spin.csv`, `errors.csv`, `thermometer.csv` | `generated/comparison.csv` | reproduced | agrees within $10^{-16}$. Three of the 74 rows differ in the last digit, because the stored table was made with matrix products. |
| Limit for independent atoms | text of `paper/report.md` | `.venv/bin/python code/figure-reproduction/bound.py` | `data/source.csv` | printed | reproduced | exact integer arithmetic |

## All numbers

`.venv/bin/python code/figure-reproduction/check_claims.py` recomputes the numbers of the report from `data/` and prints one line for each. It also tests the statements in words against limits. Expected last line: `all claims agree with the tables`.

`.venv/bin/python code/figure-reproduction/checks.py` prints the numbers of `supplementary/checks.md` and `supplementary/panels.md`.

## Quick claim checks

| Claim | Where | Command | Expected | Evidence |
|---|---|---|---|---|
| Virtual hops remove most of the difference from the experiment | Fig. 1, Table 1 | `table01_scores.py`, first number of each row | 2 and 26 of 36 distances without and with virtual hops | Monte Carlo for the spins, second-order formula for the image |
| To lowest order, virtual hops weaken the correlations by about a quarter | Fig. 1b | `checks.py`, line "Correlation with virtual hops relative to spins only" | 0.74 to 0.79 | the same |
| Spins only also agrees if its own temperature is used | Fig. 2a, Table 1 | `table01_scores.py`, last row | 28 of 36 distances at T/t = 0.15 | the same |
| Nearest neighbours show the virtual hops at every temperature | Fig. 2b | `check_claims.py`, line "more than two error bars at all temperatures" | at least 2.4 error bars | the same |
| The correction by virtual hops is too large | Fig. 3 | `checks.py`, lines "minus virtual hops up to three sites" | 0.014 to 0.023 | comparison with the published simulation at the same temperature and repulsion |
| Mixtures of states of independent atoms cannot give the measured correlations | text | `bound.py` | limits -0.1903 and -0.2043, measured -0.2388 | proof with exact arithmetic, without a joint confidence level for the two measured values |
| The formula for virtual hops is correct | Checks | `checks.py`, first lines | largest error 1.0e-03, 6.9e-05, 4.4e-06 at U/t = 20, 40, 80 | exact solution of the Hubbard model on four sites |

No blockers: all rows run from the shipped tables. The samples behind them are described in `code/src/README.md`.
