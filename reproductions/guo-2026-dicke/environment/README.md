# Environment

The figures, the tables, the checks and the exact calculation for groups of ions need NumPy, SciPy and Matplotlib and run on a laptop. The other programs in `code/src/` also need [gaussianx](https://github.com/LionSR/gaussianx).

```sh
python3.14 -m venv .venv
.venv/bin/pip install -r environment/requirements.txt             # figures, tables, checks, exact calculation
.venv/bin/pip install -r environment/requirements-gaussianx.txt   # also the approximate calculations
```

`requirements.txt` is the main specification. `requirements-gaussianx.txt` adds to it. Both pin their packages. Run all scripts from this folder with `.venv/bin/python`. Python 3.14 on macOS (Apple silicon) was used. Only the fits of `code/src/truncated_wigner.py` need a GPU to finish within minutes. On a GPU, install the matching `jaxlib` and set `JAX_PLATFORMS=cuda,cpu`.

`code/src/digitize_couplings.py` reads images with Pillow, which Matplotlib installs.
