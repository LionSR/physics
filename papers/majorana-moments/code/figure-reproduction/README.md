# Figure, table and claim checks

Run from the folder of this paper after the setup in `environment/README.md`. Outputs go to `code/figure-reproduction/generated/`, which is not committed.

## Figure and table

| Item | Paper file | Command | Input | Output | Status | Notes |
|---|---|---|---|---|---|---|
| Fig. 1 | `paper/fig1.pdf` | `.venv/bin/python code/figure-reproduction/fig01_circuit_and_errors.py` | `data/correlations.csv`, `data/errors.csv` | `generated/fig1.pdf`, `generated/fig1.png` | reproduced | (a) is a drawing. Byte-identical if the font CMU Serif is installed, otherwise with another serif font |
| Table I | in `paper/main.tex` | `.venv/bin/python code/figure-reproduction/table01_errors.py` | `data/errors.csv`, `data/timing.csv` | `generated/table01.txt` | reproduced | the time of the processor is the one stated by its authors |

## All numbers

`.venv/bin/python code/figure-reproduction/check_claims.py` recomputes the numbers of the paper and the documents from `data/` in a second and prints one line for each. Expected last line: `all claims agree with the tables`.

## Quick claim checks

Errors are root mean square errors in units of 0.001, for occupations and pairs. `check_claims.py`, `table01_errors.py` and `fig01_circuit_and_errors.py` are in `code/figure-reproduction/`, the other programs in `code/src/`.

| Claim | Paper | Command | Expected | Evidence |
|---|---|---|---|---|
| All outcomes keep their probabilities when the phase grows by pi or changes its sign | Eq. (2) | `circuit.py symmetry` (6 s) | changes below 1e-14 for random hops, phases and initial configurations on 5 to 9 sites, against more than 0.1 when the phase grows by 1 | proof, and exact states |
| At phase pi the outcomes are those of free electrons | Results | the same | line "Neel state, 30 steps: same outcomes at phase, -phase and pi - phase; free fermions at pi" | proof, and exact states on 6 to 10 sites |
| The period needs the alternating order of the layers | Results | the same, last two lines | the probabilities change by up to 0.87 and 0.36 for two other orders | exact states on 6 sites |
| Hopping keeps the length of a Majorana product, and the interaction changes it by two with the amplitude sin(phi/2) | Eq. (3) | `check_claims.py`, last line but one | deviation 0.0 | explicit matrices of one site |
| At the phase of the experiment all averages take seconds on one core, with errors about three times smaller than those of the processor | Table I | `table01_errors.py` | 2.6 s; 2.6 and 2.3 against 9.8 and 7.8, or 8.0 and 6.3 with the same symmetries imposed on the processor | calculation and released measurements against an approximate reference, the transverse contraction |
| A new run gives the same accuracy | Table I | code below | about 2 s, then `0.0026 0.0023` | new calculation against the shipped reference |
| The method works at all phases up to pi/2 | Fig. 1(d) | `check_claims.py`, line "moments, rank 96: largest error at phases up to pi/2" | 8.2 | the same reference, exact at phase 0 |
| Windows of the chain fail at weak interaction and are better at strong interaction | Fig. 1(d) | `check_claims.py`, lines that start with "windows of 14 sites" | 44 and 41 at phase 0; smaller errors than rank 96 for both quantities from phase 0.8 on | free electrons at phase 0, otherwise the reference |
| Without interaction the correlations reach across a window, with strong interaction only over a few sites | Fig. 1(c) | `check_claims.py`, lines that start with "range of the covariances" | 15 sites at phase 0, about 5 at phase 0.4 and 2.4 near pi/2 | free electrons at phase 0, otherwise the solver at rank 384 |

A new run of the solver, compared with the reference values in `data/occupations.csv`:

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python code/src/moments.py 60 -0.4 96 out.npz
.venv/bin/python - <<'EOF'
import csv
import numpy as np
rows = list(csv.reader(open("data/occupations.csv")))[1:]
p, q = (np.array([2 * int(r[k][:-1]) + (r[k][-1] == "d") for r in rows]) for k in (0, 1))
difference = np.load("out.npz")["projected"][1:, p, q] - np.array([r[2:] for r in rows], float).T
print(*(f"{np.sqrt((difference[:, chosen] ** 2).mean()):.4f}" for chosen in (p == q, p != q)))  # occupations, pairs
EOF
```

No blockers: all rows run from the shipped tables. The long calculations behind the tables are in `code/src/README.md`.
