# Figures and claim checks

Run from the folder of this reproduction after the setup in `environment/README.md`. Outputs go to `code/figure-reproduction/generated/`, which is not committed.

| Item | File | Command | Input | Output | Status |
|---|---|---|---|---|---|
| Fig. 1 | `paper/fig1.png` | `.venv/bin/python code/figure-reproduction/fig01_sweep.py` | `data/sweeps.csv`, `measured.csv` | `generated/fig1.png` | reproduced |
| Fig. 2 | `paper/fig2.png` | `.venv/bin/python code/figure-reproduction/fig02_transition.py` | `data/transitions.csv` | `generated/fig2.png` | reproduced |
| Table 1 | in `paper/report.md` | `.venv/bin/python code/figure-reproduction/table01_scores.py` | `data/measured.csv` | `generated/table01_scores.md` | reproduced |
| Table 2 | in `paper/report.md` | `.venv/bin/python code/figure-reproduction/check_claims.py` | `data/z2.csv` | printed lines | reproduced |

`.venv/bin/python code/figure-reproduction/check_claims.py` recomputes the numbers of the report and prints one line for each. It also diagonalizes the model again for the published curves and the checks. Expected last line: `all claims agree with the tables`. It takes about 20 seconds.

| Claim | Where | Expected | Evidence |
|---|---|---|---|
| The model of the experiment is reproduced | Results | largest difference from the published exact curves below 0.0001 | exact diagonalization against the vector graphics of the paper |
| The string breaks much earlier in the full theory | Fig. 1 | $\rho=1/2$ at 0.075 instead of 0.369 | exact diagonalization |
| The fall of the magnetic energy is mostly an effect of the cutoff | Fig. 2 | fall of 3% instead of 45% | the same |
| The density tells SU(2) from Z$_2$ without the cutoff | Table 2 | 0.54 and 0 just above the crossing at $g=1.14$ | the same, for both models |
| The level crossing is absent at weak coupling | Fig. 2 | no crossing from 0.5 to 1.02 | the same, with $j\leq4$ and $j\leq6$ |
