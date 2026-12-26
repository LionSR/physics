# Programs

Run from the folder of this reproduction.

| Program | Computes | Table | Cost |
|---|---|---|---|
| `model.py` | matrices, sectors and ground states of the model for any limit of the flux | | |
| `z2.py` | the Z$_2$ model and the adjustment of its couplings | | |
| `run.py` | sweeps of the mass and of the coupling, and the comparison with Z$_2$ | `sweeps.csv`, `transitions.csv`, `z2.csv` | about 20 seconds |
| `figures.py` | points and exact curves from the vector graphics of the paper; needs `pdftocairo` of poppler and the source of the paper | `measured.csv`, `published_exact.csv` | seconds |

```sh
.venv/bin/python code/src/run.py --output runs
.venv/bin/python code/src/figures.py SOURCE/new_experimental_figures --output runs
```
