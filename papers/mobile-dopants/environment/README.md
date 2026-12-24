# Environment

The figures and the claim check need NumPy and Matplotlib and take seconds on a laptop. The calculations for one hole also need SciPy, QuSpin and Numba. The programs for superpositions of determinants use [gaussianx](https://github.com/LionSR/gaussianx).

```sh
python3.14 -m venv .venv
.venv/bin/pip install -r environment/requirements.txt             # figures, claim check, one hole
.venv/bin/pip install -r environment/requirements-gaussianx.txt   # also the superpositions
```

`requirements.txt` is the main specification and is enough for the figures, the table and all checks. `requirements-gaussianx.txt` adds to it. Both pin their packages.

Run all scripts from the folder of this paper with `.venv/bin/python`. Python 3.14 was used on macOS (Apple silicon) and Linux (x86-64). QuSpin has no release for Python 3.15.

The paper needs a LaTeX installation with REVTeX 4.2 and TikZ: `latexmk -pdf main.tex` in `paper/`.
