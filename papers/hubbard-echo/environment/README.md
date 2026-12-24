# Environment

Tested on macOS (arm64) with Python 3 for the figures, and on Linux x86-64 with GCC 11 for the calculations.

```sh
python3 -m venv .venv
.venv/bin/pip install -r environment/requirements.txt
```

Run scripts with `.venv/bin/python` from the repository root. The paper needs a LaTeX installation with REVTeX 4.2 and TikZ: `latexmk -pdf main.tex` in `paper/`.
