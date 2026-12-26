# Figure, table and claim checks

Run from the folder of this comparison after the setup in `environment/README.md`. Outputs go to `code/figure-reproduction/generated/`, which is not committed. Every command takes a few seconds.

## Figures and tables

| Item | File | Command | Input | Output | Status | Notes |
|---|---|---|---|---|---|---|
| Fig. 1 | `paper/fig1.png` | `.venv/bin/python code/figure-reproduction/fig01_temperature.py` | `data/canonical.csv.gz`, `measurements.csv`, `published_fit.csv` | `generated/fig1.png` | reproduced | byte-identical with the pinned packages |
| Fig. 2 | `paper/fig2.png` | `.venv/bin/python code/figure-reproduction/fig02_cell.py` | `data/canonical.csv.gz`, `measurements.csv`, `published_fit.csv` | `generated/fig2.png` | reproduced | byte-identical with the pinned packages |
| Fig. 3 | `paper/fig3.png` | `.venv/bin/python code/figure-reproduction/fig03_bound.py` | `data/bounds.csv` | `generated/fig3.png` | reproduced | byte-identical with the pinned packages |
| Fig. S1 | `supplementary/figs1.png` | `.venv/bin/python code/figure-reproduction/figs1_deviations.py` | `data/comparison.csv`, `published_fit.csv` | `generated/figs1.png` | reproduced | byte-identical with the pinned packages |
| Table 1 | in `paper/report.md` | `.venv/bin/python code/figure-reproduction/table01_deviations.py` | `data/comparison.csv`, `published_fit.csv` | `generated/table01_deviations.md` | reproduced | |
| Predictions | `data/predictions.csv`, `comparison.csv`, `summary.csv` | `.venv/bin/python code/figure-reproduction/compare.py` | `data/canonical.csv.gz`, `measurements.csv` | the same names in `generated/` | reproduced | byte-identical |
| Limit for mixtures | `data/bounds.csv` | `.venv/bin/python code/figure-reproduction/bound.py` | `data/measurements.csv` | `generated/bounds.csv` | reproduced | byte-identical. It also prints the numbers of `supplementary/bound.md` |

`data/measurements.csv` and `data/published_fit.csv` come from two files of the data release. These commands download them, check their checksums, repeat the extraction and compare the result with the shipped tables. Expected last lines: both tables are `identical`.

```sh
mkdir -p runs/release
curl -fL -o runs/release/rectifiedSpinCorrelations.csv 'https://edmond.mpg.de/api/access/datafile/334585?format=original'
curl -fL -o runs/release/rectifiedSpinCorrelations_QMC.csv 'https://edmond.mpg.de/api/access/datafile/334576?format=original'
.venv/bin/python code/figure-reproduction/measurements.py runs/release
```

## All numbers

`.venv/bin/python code/figure-reproduction/check_claims.py` recomputes the numbers of the report from `data/` and prints one line for each. It also tests the statements in words against limits. Expected last line: `all claims agree with the tables`.

`.venv/bin/python code/figure-reproduction/checks.py` prints the numbers of `supplementary/panels.md` and `supplementary/checks.md`.

## Quick claim checks

| Claim | Where | Command | Expected | Evidence |
|---|---|---|---|---|
| On twelve sites the correlation of diagonal neighbours is too strong by about half | Figs. 1 and 2 | `check_claims.py`, line "they overestimate the correlation of diagonal neighbours" | 1.56 times the measured value near half filling | exact solution of a small lattice against released data |
| Larger lattices do not have this excess | Fig. 1 | `check_claims.py`, line "because the published calculation on larger lattices" | ratio 1.00 | published Monte Carlo, whose temperature was fitted to the data |
| Additional shared neighbours strengthen the correlation on the diagonal | Fig. 2c | `checks.py`, lines "Spins with Heisenberg exchange" | the two diagonal directions differ by factors between 1.18 at T/J = 0.5 and 1.94 at T/J = 4 | exact solution of a spin model on the same lattice. That this explains a part of the excess is an inference |
| Spin-projected superpositions reduce the average error at low temperature more than tenfold | Table 1, Fig. S1 | `check_claims.py`, line "it reduces the average error by a factor of more than ten" | 11.4 | approximations against the exact solution on twelve sites |
| Their agreement with the experiment on the diagonal is in part a cancellation | Table 1 | `table01_deviations.py`, last four rows | mean signed differences +0.0233 (exact minus experiment) and −0.0066 (approximation minus exact) | the same |
| In 21 data sets the measured correlations violate the limit for mixtures of Gaussian states | Fig. 3 | `bound.py`, second line | 21 of 119 data sets | mathematical limit and released data |
| The limit separates known states | Checks | `bound.py`, lines "antiferromagnet" and "singlets" | $B=-0.3175$ and $-0.6069$ | exact values |
| The stored exact solution is correct for one and two atoms | Checks | `checks.py`, line "Few atoms, Exact" | differences below $10^{-13}$ | independent calculation in NumPy |

No blockers: all rows run from the shipped tables. The calculations behind them are described in `code/src/README.md`.
