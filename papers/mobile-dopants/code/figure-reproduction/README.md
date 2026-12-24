# Figure, table and claim checks

Run from the folder of this paper after the setup in `environment/README.md`. Outputs go to `code/figure-reproduction/generated/`, which is not committed.

## Figures and table

| Item | Paper file | Command | Input | Output | Status | Notes |
|---|---|---|---|---|---|---|
| Fig. 1 | `paper/fig_picture.pdf` | `mkdir -p code/figure-reproduction/generated && pdflatex -output-directory=code/figure-reproduction/generated paper/fig_picture.tex` | `paper/fig_picture.tex` | `generated/fig_picture.pdf` | reproduced | drawing in TikZ, no data. Needs LaTeX. The file differs from the one in `paper/` only in its time stamp |
| Fig. 2 | `paper/fig2.pdf` | `.venv/bin/python code/figure-reproduction/fig02_correlations.py` | `data/comparison.csv`, `half_filling.csv`, `windows.csv`, `no_doublons.csv`, `clusters.csv`, `boundaries.csv`, `local_weights.csv` | `generated/fig2.pdf`, `generated/fig2.png` | reproduced | byte-identical if the font CMU Serif is installed, otherwise with another serif font |
| Table I | in `paper/main.tex` | `.venv/bin/python code/figure-reproduction/table01_deviations.py` | `data/boundaries.csv`, `local_weights.csv`, `clusters.csv`, `dopants_twelve_sites.csv` | `generated/table01.txt` | reproduced | |

Errors (deviations) are the mean absolute error of the three correlations next to the hole, divided by the mean size of their exact values. The exact values are means over periodic and antiperiodic boundaries unless stated otherwise. `results.py` calculates them from the tables for the figure, the table and the check.

## All numbers

`.venv/bin/python code/figure-reproduction/check_claims.py` recomputes the numbers of the paper and the documents from `data/` in two seconds and prints one line for each. Expected last line: `all claims agree with the tables`.

## Quick claim checks

`check_claims.py` and `table01_deviations.py` are in this folder, the other programs in `code/src/`. Pairs of numbers are for t' = 0.14t and -0.14t.

| Claim | Paper | Command | Expected | Evidence |
|---|---|---|---|---|
| Local weights give the correlations next to one hole | Eq. (2), Table I | `table01_deviations.py`, row "Eq. (2), 20 sites, mean over boundaries" | errors of 7 / 6% at T = t/2, 11 / 11% at t/3 and 13 / 20% at t/4 | sum over all spin states against exact averages |
| They contain the antiparallel pair across the hole | Fig. 2(d) | `check_claims.py`, line "pair across the hole, 20 sites, T = t/3" | -0.042 / -0.103, exact -0.044 / -0.103 | the same |
| A few sites are enough for the motion of the hole | Fig. 2(c) | `check_claims.py`, lines "deviation (%) for clusters of 1, 5, 9, 13 sites" | 124, 68, 9, 11% / 115, 46, 22, 11% | exact weights of all spins with the hole at rest, times the factor of the cluster |
| Mixtures of Gaussian states with positive weights have no antiparallel pair across a dopant | Fig. 2(a) | `check_claims.py`, lines that start with "across a dopant" | antiparallel at all 15 settings in the experiment and in the sum with signs, between -0.001 and 0.011 in the positive mixture | published values, and Monte Carlo of the reproduction record named in `data/README.md` |
| Near half filling the Pauli principle limits the antiferromagnetism of such mixtures | "Why Gaussian states fail" | `bound.py` (1 s) and `check_claims.py`, lines "bound" and "settings below the bound" | 203 disks without failure, 5 measured settings below the bound | proof with a numerical part in integer arithmetic (`supplementary/bound.md`), published values |
| Superpositions with single exchanges get worse as the lattice grows, windows do not | Fig. 2(b) | `check_claims.py`, lines "superposition, T = t/4" and "windows, T = t/4" | 11, 17, 32 and 39% too small on 12, 16, 36 and 64 sites; windows within 2% | exact on 12 sites, otherwise Monte Carlo against the sum with signs |
| In the frame of the hole every hop shifts all spins | Eq. (3) | `frame.py` (1 s) | `hops, differences, signs: 960 0 {-1}` | all hops and spin states of a 3 x 2 torus |
| A Gaussian state that starts from fixed spins does not move the hole | Methods | `check_claims.py`, line "configurations in which a hop or its derivative is not zero" | 0 and 0 of 12000 | argument in `supplementary/method.md`, and random spin states |
| At the interaction of the experiment the model with a hole is far from the Hubbard model | Table I, last row | `table01_deviations.py` | 92 / 34%, 101 / 37% and 105 / 37% | exact averages on 12 sites |
| A new run of Eq. (2) gives the shipped values | Fig. 2(d) | example in `skills/local-weights/SKILL.md` (about 2 min) | the rows for 64 sites in `data/local_weights.csv` within the statistical errors | new calculation |

No blockers: all rows run from the shipped tables, except the last one, which starts from the beginning. The long calculations behind the tables are in `code/src/README.md`.
