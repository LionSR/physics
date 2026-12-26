# Environment

The figures, the tables and the checks need NumPy and Matplotlib and take seconds on a laptop. Reading the workbook also needs openpyxl, and reading the figures of the experiment needs `pdftocairo` and `pdfimages` from Poppler (26.12 was used). The exact calculations on small lattices need SciPy and QuSpin.

```sh
python3.14 -m venv .venv
.venv/bin/pip install -r environment/requirements.txt             # figures, tables, checks, evaluation of the samples
.venv/bin/pip install -r environment/requirements-workbook.txt    # also code/src/workbook.py
.venv/bin/pip install -r environment/requirements-exact.txt       # also the exact calculations in code/src
```

`requirements.txt` is the main specification. All files pin their packages. Run all scripts from this folder with `.venv/bin/python`. Python 3.14 was used on macOS (Apple silicon), and for the exact calculations on Linux (x86-64).
