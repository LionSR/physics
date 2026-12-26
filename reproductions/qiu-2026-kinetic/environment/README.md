# Environment

The figures, the table and the checks need NumPy, SciPy and Matplotlib and take seconds on a laptop. The sampling programs in `code/src/` also need [gaussianx](https://github.com/LionSR/gaussianx).

```sh
python3.14 -m venv .venv
.venv/bin/pip install -r environment/requirements.txt             # figures, table, checks
.venv/bin/pip install -r environment/requirements-gaussianx.txt   # also the samples
```

`requirements.txt` is the main specification. `requirements-gaussianx.txt` adds to it. Both pin their packages. Run all scripts from this folder with `.venv/bin/python`. Python 3.14 was used on macOS (Apple silicon) and Linux (x86-64). QuSpin, which only `code/src/exact.py` needs, has no release for Python 3.15.

The samples were computed with an earlier version of the same sampler. The pinned version gives the same tables from the stored samples. It differs in one function, which diagonalizes the hopping matrix in a way that is also safe on GPUs.
