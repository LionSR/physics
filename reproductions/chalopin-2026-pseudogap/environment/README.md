# Environment

The figures, the table and the checks need only the packages in `requirements.txt` and take seconds on a laptop. The program in `code/src/` also needs [gaussianx](https://github.com/LionSR/gaussianx) and QuSpin.

```sh
python3.14 -m venv .venv
.venv/bin/pip install -r environment/requirements.txt             # figures, table, checks
.venv/bin/pip install -r environment/requirements-gaussianx.txt   # also the calculations on twelve sites
```

`requirements.txt` is the main specification. `requirements-gaussianx.txt` adds to it. Both pin their packages. Run all scripts from this folder with `.venv/bin/python`. This folder was tested with Python 3.14 on macOS (Apple silicon). QuSpin has no release for Python 3.15.

The stored traces were computed with an earlier version of the same program. For two atoms the pinned version agrees with them within $3\times10^{-9}$ (`supplementary/checks.md`).
