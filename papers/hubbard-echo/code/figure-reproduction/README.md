# Figures

Run from the folder of this paper with the environment of `environment/README.md`. Outputs go to `code/figure-reproduction/generated/`, which is not committed.

| Item | Paper file | Command | Input | Output | Status | Notes |
|---|---|---|---|---|---|---|
| Fig. 1 | `paper/fig_picture.pdf` | `pdflatex -output-directory=code/figure-reproduction/generated paper/fig_picture.tex` | none | `generated/fig_picture.pdf` | reproduced | TikZ diagram; create `generated/` first |
| Fig. 2 | `paper/fig_echo.pdf` | `.venv/bin/python code/figure-reproduction/fig02_echo.py` | `data/echo_4x4.csv`, `data/infinite_u_3x3.csv`, `data/magnetization.csv` | `generated/fig_echo.pdf` | reproduced from tables | see below |

Phases above pi in Fig. 2(a,b) are drawn from the exact symmetry about pi of this real-gauge circuit. The computed points are at phases up to pi, and one phase above pi was computed as a check.

The table of Fig. 2(c) is recomputed by `code/src/infinite_u.py` in under a minute. The tables of Fig. 2(a,b,d) need a large node (`code/src/README.md`) and have not been recomputed from this folder.
