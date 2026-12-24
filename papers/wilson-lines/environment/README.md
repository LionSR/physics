# Environment

## Summary

The figures, tables and claim checks need Python with NumPy, SciPy, Matplotlib and QuSpin, and run in seconds on a laptop. The scripts that regenerate the data also need a C++17 compiler and `make`. Python 3.14.11 was used on macOS and 3.14.6 on Linux, and no other version was tested. The pinned packages declare support for Python 3.12 to 3.14 only: NumPy and SciPy need at least 3.12, and QuSpin has no release for 3.15, where the installation fails.

## Dependency Files

- [`requirements.txt`](requirements.txt): pinned packages for the figures, tables and checks. This is the main specification.
- [`requirements-raw-data.txt`](requirements-raw-data.txt): the same plus h5py, only for scripts that read the published HDF5 files.

## Setup

```sh
python3.14 -m venv .venv
.venv/bin/pip install -r environment/requirements.txt
make -C code/cpp
```

Run every script from the folder of this paper with `.venv/bin/python`. The environment takes about 0.8 GB. `make` is not needed for the figures and tables.

## External Or Licensed Software

| Software | Needed for | Required |
|---|---|---|
| C++17 compiler and `make` | samplers and state vectors in `code/cpp/` | only for `code/regenerate/` and `check_small_systems.py` |
| Poppler (`pdftocairo`, `pdftotext`) | `code/regenerate/published_lines.py` | no |
| LaTeX with `latexmk` and the packages newtx, helvet, microtype, natbib, titlesec, caption and booktabs | compiling `paper/main.tex` and `paper/supplement.tex` | no, the PDFs are included |

No licensed software is used. The published raw data are downloaded from Zenodo, see [`data/README.md`](../data/README.md).

## Gitignored Local Environment Artifacts

`.venv/`, `code/cpp/build/`, `code/figure-reproduction/generated/`, `code/regenerate/generated/` and `data/raw/`.

## Validation Evidence

All checks ran between 22 and 24 December 2026 on macOS 27.3 (Apple silicon) with Python 3.14.11, Apple clang 21 and the pinned packages, in a fresh copy of this folder at another path. An AI system ran them.

| Check | Result |
|---|---|
| the five figure and eight table scripts | all run, about 1 to 3 s each; the figures are byte-identical to those in `paper/` |
| `check_claims.py` | 864 of 864 comparisons pass, 20 s |
| `make -C code/cpp` and `check_small_systems.py` | 22 of 22 checks pass, 50 s |
| the fourteen scripts in `code/regenerate/` that make tables, without options | all agree with the shipped tables, times in [`code/README.md`](../code/README.md) |
| `python3.14 -m venv .venv` and `pip install -r environment/requirements.txt` as written above | done in a fresh copy on 24 December |

The long runs were done with this package on Linux (x86, GCC 11, Python 3.14.6): `random_lines.py`, `exact_lines.py` and `open_lattice.py` with `--all`, the samples of `clusters.py` and `trapped_ion.py` at U = 0 and all state vectors on 20 sites. All of them agree with the shipped tables, and the samples at U = 0 are the same on both systems.
