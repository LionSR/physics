# Figure, table and claim checks

Run from the folder of this reproduction after the setup in `environment/README.md`. Outputs go to `code/figure-reproduction/generated/`, which is not committed. Every command takes about a second.

## Figures and tables

| Item | File | Command | Input | Output | Status | Notes |
|---|---|---|---|---|---|---|
| Fig. 1 | `paper/fig1.png` | `.venv/bin/python code/figure-reproduction/fig01_time.py` | `data/measured.csv`, `circuits.csv` | `generated/fig1.png` | reproduced | byte-identical with the pinned packages |
| Fig. 2 | `paper/fig2.png` | `.venv/bin/python code/figure-reproduction/fig02_light.py` | `data/pair_map.csv`, `measured.csv`, `displacements.csv` | `generated/fig2.png` | reproduced | byte-identical with the pinned packages |
| Fig. 3 | `paper/fig3.png` | `.venv/bin/python code/figure-reproduction/fig03_steps.py` | `data/measured.csv`, `circuits.csv` | `generated/fig3.png` | reproduced | byte-identical with the pinned packages |
| Table 1 | in `paper/report.md` | `.venv/bin/python code/figure-reproduction/table01_values.py` | `data/measured.csv`, `circuits.csv` | `generated/table01_values.md` | reproduced | |
| Table 2 | in `paper/report.md` | `.venv/bin/python code/figure-reproduction/table02_errors.py` | `data/measured.csv`, `circuits.csv`, `size_check.csv` | `generated/table02_errors.md` | reproduced | |
| Comparison | `data/pairing.csv`, `distance.csv`, `direction.csv`, `noise.csv` | `.venv/bin/python code/figure-reproduction/compare.py` | `data/measured.csv`, `circuits.csv` | the same names in `generated/` | reproduced | byte-identical |

Table 3 of the report states results in words, with a few numbers from `data/measured.csv`. `check_claims.py` tests both.

## All numbers

`.venv/bin/python code/figure-reproduction/check_claims.py` recomputes the numbers of the report from `data/` and prints one line for each. It also tests the statements in words against limits. Expected last line: `all claims agree with the tables`.

`.venv/bin/python code/figure-reproduction/checks.py` does the same for `supplementary/panels.md` and `supplementary/checks.md`, including all their tables. It ends with the same line.

## Quick claim checks

| Claim | Where | Command | Expected | Evidence |
|---|---|---|---|---|
| The exact circuit agrees with the mitigated values | Fig. 1a and b | `check_claims.py`, line "seven of the eight points" | 7 of 8 | exact calculation on 16 sites against published values |
| For the staggered sum this is a weak test | Table 1 | `check_claims.py`, line "no more than about two of their large error bars" | 2.02 for the circuit without light | the same |
| More than half of the increase also occurs without light | Fig. 1a, Table 1 | `check_claims.py`, line "57% of the increase" | 56.84 | calculation only, the device did not run this circuit |
| The doublon density needs the light | Fig. 1b | `check_claims.py`, line "the raw density lies above it" | 12 standard errors above 1/4 | released shots |
| The correlation between diagonal neighbours needs the light | Fig. 2a | `check_claims.py`, line "cannot explain the measured strength" | 5.9 standard errors stronger than in the circuit without light, for the sum of both diagonals | released data against the calculation |
| The direction of the field shows on the device | Fig. 2b | `checks.py`, line "The difference between the two directions" | 0.0770(64) after the pulse and −0.0065(18) before it | released shots |
| The signs are the reverse of those in η pairing | Fig. 2a | `check_claims.py`, line "The measured and the calculated signs are the reverse" | at least 3.4 standard errors for each displacement | released data |
| The size of the signal depends on the time steps | Fig. 3 | `check_claims.py`, line "24 short steps" | 0.384 and 0.136 | calculation |
| At the later times it depends less on them, and most of the increase then needs the light | Results | `checks.py`, lines "With 24 steps it is" and "The rise without light is then" | 87% and 79% of the value with two steps, 14% and 24% without light | calculation |
| The calculation is correct | Checks | `checks.py`, line "the values agree within" | largest difference 2.2e-08 | published exact values on 16 sites |

No blockers: all rows run from the shipped tables. The programs behind them are described in `code/src/README.md`.
