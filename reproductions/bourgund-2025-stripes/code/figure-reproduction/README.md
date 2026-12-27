# Figure, table and claim checks

Run from the folder of this comparison after the setup in `environment/README.md`. Outputs go to `code/figure-reproduction/generated/`, which is not committed. Every command takes a few seconds.

## Figures and tables

| Item | File | Command | Input | Output | Status | Notes |
|---|---|---|---|---|---|---|
| Fig. 1 | `paper/fig1.png` | `.venv/bin/python code/figure-reproduction/fig01_system.py` | `data/two_chain_hopping.csv` | `generated/fig1.png` | reproduced | byte-identical with the pinned packages |
| Fig. 2 | `paper/fig2.png` | `.venv/bin/python code/figure-reproduction/fig02_distance.py` | `data/published_tables.csv`, `published_figures.csv`, `tensor_network.csv` | `generated/fig2.png` | reproduced | byte-identical with the pinned packages |
| Fig. 3 | `paper/fig3.png` | `.venv/bin/python code/figure-reproduction/fig03_doping.py` | the same | `generated/fig3.png` | reproduced | byte-identical with the pinned packages |
| Fig. 4 | `paper/fig4.png` | `.venv/bin/python code/figure-reproduction/fig04_two_chains.py` | the same, and `data/preparation.csv` | `generated/fig4.png` | reproduced | byte-identical with the pinned packages |
| Tables 1, 2, S1 and S2 | in `paper/report.md` and `supplementary/details.md` | `.venv/bin/python code/figure-reproduction/checks.py` | all tables of `data/` | printed, parts `simulated`, `report_places`, `scores` and `adjusted` | reproduced | |
| Residuals | `data/comparison.csv` | `.venv/bin/python code/figure-reproduction/compare.py` | `data/published_tables.csv`, `published_figures.csv`, `tensor_network.csv` | `generated/comparison.csv` | reproduced | |

## All numbers

`.venv/bin/python code/figure-reproduction/check_claims.py` recomputes the numbers of the report and the supplementary files from `data/` and prints one line for each. It also tests many of the statements in words against limits, with the sign of every central difference. Expected last line: `all claims agree with the tables`.

`.venv/bin/python code/figure-reproduction/checks.py` prints all tables of `supplementary/checks.md`, `supplementary/details.md` and the report.

## Quick claim checks

| Claim | Where | Command | Expected | Evidence |
|---|---|---|---|---|
| About 30% of the empty sites are not holes, and about 40% of a correlation is left, if the additional empty sites are at random places | text | `checks.py`, part `groups` | 30% to 33%, factors 0.44 to 0.37 | published detection, doubly occupied sites and numbers of images |
| At most about half of the virtual hops can be visible in the images | text | `checks.py`, line "difference between neighbouring chains" and the next one | 0.030(4) atoms per site measured, 0.06 to 0.08 expected for all hops | published mean density and doubly occupied sites, exact small lattices |
| The places of the additional empty sites change the comparison | Table 2 | `checks.py`, part `report_places` | exchange only, neighbouring chains: +0.013(6) at random, +0.037(7) like the holes, −0.013(6) with half of the virtual hops visible | exact images of small lattices, preliminary tensor network |
| The published simulation comes close to the experiment between neighbouring chains | Table 1 | `checks.py`, part `simulated` | +0.084 against +0.069(10) | source data of the journal |
| Two and three chains apart the experiment shows more than the exchange gives | Fig. 3, Table S1 | `checks.py`, part `scores`, row "Exchange only", 0.40 | −0.014(6) and −0.023(7), prediction minus measurement | measured values, preliminary tensor network |
| Holes in far chains prefer similar positions along the chains | Fig. 2c | `checks.py`, part `aligned` | +0.020(7) at the same position, +0.002(4) if displaced by three to six sites | published map |
| The hopping over two chains depends on the kind of chain | Fig. 1 | `checks.py`, part `hoppings` | 93 Hz between higher and 5 Hz between lower chains, estimate 22 Hz | exact solution of three sites |
| Neither the preparation nor a weaker coupling removes the difference | Fig. 4b, Table S2 | `checks.py`, part `adjusted` | two chains apart −0.027(6) after ramp and freezing, −0.018(6) without any repulsion | exact evolution on small lattices, preliminary tensor network |

The states of the tensor network cannot be repeated from this folder yet (`code/src/README.md`).
