# Code

Run from the folder of this paper with the environment of `environment/README.md`.

| File | Role |
|---|---|
| `cooling.py` | the three protocols as channels of `gaussianx.models.gaussian_cooling`, and the formulas of the paper |
| `compute.py` | computes the tables in `data/`. All of them take about two minutes on 8 cores: `.venv/bin/python code/src/compute.py --workers 8`. Name tables to compute only those; `--out DIR` writes elsewhere |
| `check.py` | tests Eqs. (9), (11), (14), (21) and (24) against gaussianx, and the optimum of Eqs. (12) and (13): `.venv/bin/python code/src/check.py`, less than a minute |

The parameters of the single cycle are searched, and `thermal_spread.csv` and `gibbs_time.csv` are computed, with the two-level systems. All other numerical columns come from gaussianx.

The random protocol and the published figures of arXiv:2503.24330 and arXiv:2606.20551 are reproduced separately in [gaussianx](https://github.com/LionSR/gaussianx).
