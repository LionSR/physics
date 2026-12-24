# Figures and tables

Run from the folder of this paper with the environment of `environment/README.md`. Outputs go to `code/figure-reproduction/generated/`, which is not committed.

| Item | Paper file | Command | Input | Output | Status | Notes |
|---|---|---|---|---|---|---|
| Fig. 1 | `paper/fig_modes.pdf` | `.venv/bin/python code/figure-reproduction/fig01_modes.py` | `data/modes.csv` | `generated/fig_modes.pdf` | reproduced | (a) is a drawing |
| Fig. 2 | `paper/fig_scaling.pdf` | `.venv/bin/python code/figure-reproduction/fig02_scaling.py` | `data/cycle_length.csv`, `data/total_time.csv`, `data/noise.csv` | `generated/fig_scaling.pdf` | reproduced | |
| Fig. 3 | `paper/fig_exact.pdf` | `.venv/bin/python code/figure-reproduction/fig03_exact.py` | `data/saturation.csv`, `data/occupations.csv`, `data/thermal_bath.csv` | `generated/fig_exact.pdf` | reproduced | |
| Table II | in `paper/main.tex` | none | none | none | literature | read from the cited papers |
| Table I | in `paper/main.tex` | none | none | none | analytical | the scalings are derived in Sec. III |

The tables in `data/` are recomputed by `code/src/compute.py` in about two minutes.
