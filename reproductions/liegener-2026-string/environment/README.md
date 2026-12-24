# Environment

NumPy, SciPy and Matplotlib are enough. Everything takes seconds on a laptop.

```sh
python3.14 -m venv .venv
.venv/bin/pip install -r environment/requirements.txt
```

`requirements.txt` pins the packages. Run all scripts from this folder with `.venv/bin/python`. Only `code/src/figures.py` needs another program, `pdftocairo` of poppler.
