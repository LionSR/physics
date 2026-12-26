# Figure, table and claim checks

Run from the folder of this reproduction after the setup in `environment/README.md`. Outputs go to `code/figure-reproduction/generated/`, which is not committed. Every command takes a few seconds.

## Figures and tables

| Item | File | Command | Input | Output | Status | Notes |
|---|---|---|---|---|---|---|
| Fig. 1 | `paper/fig1.png` | `.venv/bin/python code/figure-reproduction/fig01_doping.py` | `data/measured.csv`, `published_simulations.csv`, `diagrammatic.csv`, `peps.csv` | `generated/fig1.png` | reproduced | byte-identical with the pinned packages |
| Fig. 2 | `paper/fig2.png` | `.venv/bin/python code/figure-reproduction/fig02_excess.py` | `data/measured.csv`, `warm.csv`, `published_simulations.csv`, `diagrammatic.csv`, `peps.csv` | `generated/fig2.png` | reproduced | byte-identical with the pinned packages |
| Fig. 3 | `paper/fig3.png` | `.venv/bin/python code/figure-reproduction/fig03_tensor_network.py` | `data/pattern.csv`, `peps.csv`, `measured.csv`, `published_simulations.csv` | `generated/fig3.png` | reproduced | byte-identical with the pinned packages |
| Tables 1 and 2 | in `paper/report.md` | `.venv/bin/python code/figure-reproduction/table01_excess.py` | the same | `generated/tables.md` | reproduced | |
| Residuals | `data/comparison.csv` | `.venv/bin/python code/figure-reproduction/compare.py` | `data/measured.csv`, `published_simulations.csv` | `generated/comparison.csv` | reproduced | |

## All numbers

`.venv/bin/python code/figure-reproduction/check_claims.py` recomputes the numbers of the report from `data/` and prints one line for each. It also tests many of the statements in words against limits. Expected last line: `all claims agree with the tables`.

`.venv/bin/python code/figure-reproduction/checks.py` prints the numbers of `supplementary/checks.md`, and `table01_excess.py` prints its tables of the exact simulation, the series expansion and the tensor network after Tables 1 and 2 of the report.

## Quick claim checks

| Claim | Where | Command | Expected | Evidence |
|---|---|---|---|---|
| Beyond nearest neighbours the experiment is stronger than the approximate simulation | Figs. 1 and 2a, Table 1 | `table01_excess.py`, first row | +0.008(8), +0.035(9), +0.031(9), +0.016(8) | measured values and published simulation |
| A wrong doping does not explain it | text | `checks.py`, lines "shift of the doping" | −0.008 between nearest neighbours, −0.032 and −0.030 at √2 and 2 | the same |
| At $T=0.25t$ the approximate simulation is too weak, clearly at √2, and at 2 and √5 for dopings below 10% | Fig. 2b, Table 1 | `table01_excess.py`, row "Exact simulation", 0.25 | −0.003(3), +0.016(4), +0.009(5), +0.007(4). The rows of the single dopings are in the same output | two published simulations |
| At $T=0.1t$ the series expansion agrees with the experiment and not with the approximate simulation at √2 | Figs. 1b and 2a, Table 1 | `table01_excess.py`, row "Series expansion", 0.1 | −0.001(8), +0.037(10) at the distances 1 and √2 | published series expansion, three dopings |
| The sum of the series over all distances does not support the excess at longer distances | text | `table01_excess.py`, rows with "Series expansion" and "Experiment" after the single dopings | 2.24(10) for the site itself and the distances 1 and √2, 2.15(24) for all distances | published series expansion, doping known only roughly |
| The tensor network does not decide the question for the longer distances yet | Fig. 3d, Table 1 | `table01_excess.py`, rows "Tensor network" and those of the single states | for full stripes +0.026(2) at √2 on 16 × 16 sites, but +0.004(2) on 8 × 8 sites after the optimization | preliminary states, sampling error only |

The values of the tensor network cannot be repeated from this folder yet (`code/src/README.md`).
