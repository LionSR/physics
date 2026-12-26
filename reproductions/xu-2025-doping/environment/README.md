# Environment

The figures, the tables and the checks need NumPy and Matplotlib and take seconds on a laptop. Reading the workbooks also needs openpyxl, and reading the vector graphics of the series expansion needs `pdftocairo` from Poppler (26.12 was used).

```sh
python3.14 -m venv .venv
.venv/bin/pip install -r environment/requirements.txt             # figures, tables, checks
.venv/bin/pip install -r environment/requirements-workbook.txt    # also code/src/workbook.py
```

`requirements.txt` is the main specification. Both files pin their packages. Run all scripts from this folder with `.venv/bin/python`. Python 3.14 was used on macOS (Apple silicon).
