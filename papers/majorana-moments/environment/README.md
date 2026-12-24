# Environment

Tested with Python 3.14 on macOS (arm64) for the figure and the solvers, and on Linux x86-64 with GCC 11 for all calculations.

```sh
python3.14 -m venv .venv
.venv/bin/pip install -r environment/requirements.txt
```

`environment/requirements.txt` pins the versions used on macOS. The figure, the table and `check_claims.py` need NumPy and Matplotlib only. ffsim and PySCF are for exact states of short chains. The two solvers compile their kernels with `g++` when they start and link the BLAS library inside SciPy on Linux, or that of the system elsewhere.

Run scripts with `.venv/bin/python` from this folder. One thread per run gives the times of the paper: set `OPENBLAS_NUM_THREADS=1` (`VECLIB_MAXIMUM_THREADS=1` on macOS). The paper needs a LaTeX installation with REVTeX 4.2: `latexmk -pdf main.tex` in `paper/`.
