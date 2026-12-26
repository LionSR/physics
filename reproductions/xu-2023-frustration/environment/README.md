# Environment

The figures, the table and the checks need NumPy, SciPy and Matplotlib and take seconds on a laptop. The sampling program and the test of the time step in `code/src/` also need [gaussianx](https://github.com/LionSR/gaussianx).

```sh
python3.14 -m venv .venv
.venv/bin/pip install -r environment/requirements.txt             # figures, table, checks
.venv/bin/pip install -r environment/requirements-gaussianx.txt   # also the samples
```

`requirements.txt` is the main specification. `requirements-gaussianx.txt` adds to it. Both pin their packages. Run all scripts from this folder with `.venv/bin/python`. The figures, the checks and the short example were tested with Python 3.14 on macOS (Apple silicon).

The samples were computed with gaussianx of 21 December 2026. In a short test the pinned version gives identical chains.
