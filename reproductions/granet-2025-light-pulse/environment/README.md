# Environment

The figures, the tables and the checks need NumPy and Matplotlib and take seconds on a laptop. The programs in `code/src/` also need [gaussianx](https://github.com/LionSR/gaussianx), except `extract.py`, which needs NumPy only.

```sh
python3.14 -m venv .venv
.venv/bin/pip install -r environment/requirements.txt             # figures, tables, checks
.venv/bin/pip install -r environment/requirements-gaussianx.txt   # also the circuits
```

`requirements.txt` is the main specification. `requirements-gaussianx.txt` adds to it. Both pin their packages. Run all scripts from this folder with `.venv/bin/python`. Python 3.14 was used on macOS (Apple silicon) and Linux (x86-64). QuSpin, which only `code/src/check_quspin.py` needs, has no release for Python 3.15.
