# Environment

Needs Python 3.13 or later; tested on macOS (arm64) with Python 3.15. Run from the folder of this paper:

```sh
python3 -m venv .venv
.venv/bin/pip install -r environment/requirements.txt
```

The requirements fix the commit of [gaussianx](https://github.com/LionSR/gaussianx) with which the tables were computed. Run the scripts with `.venv/bin/python`. No compiler, GPU or other software is needed. The paper needs a LaTeX installation with REVTeX 4.2: `latexmk -pdf main.tex` in `paper/`.
