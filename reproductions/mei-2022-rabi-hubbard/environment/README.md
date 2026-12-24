# Environment

The figures, the tables and the checks need NumPy, SciPy and Matplotlib. The programs in `code/src/` also need [gaussianx](https://github.com/LionSR/gaussianx), except `code/src/read_figures.py`, which needs NumPy and pypdf.

```sh
python3.14 -m venv .venv
.venv/bin/pip install -r environment/requirements.txt             # figures, tables, checks
.venv/bin/pip install -r environment/requirements-gaussianx.txt   # also the calculations
```

`requirements.txt` is the main specification. `requirements-gaussianx.txt` adds to it. Both pin their packages. Run all scripts from this folder with `.venv/bin/python`. Python 3.14 on macOS (Apple silicon) was used. No GPU is needed.
