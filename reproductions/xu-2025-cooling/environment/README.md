# Environment

The figures, the table and the checks need NumPy and Matplotlib and take seconds on a laptop. The programs in `code/src/` also need [gaussianx](https://github.com/LionSR/gaussianx) and openpyxl, and the samples need [Julia](https://julialang.org/downloads/) with [SpinMonteCarlo.jl](https://github.com/yomichi/SpinMonteCarlo.jl/tree/v1.2.2).

```sh
python3.14 -m venv .venv
.venv/bin/pip install -r environment/requirements.txt             # figures, table, checks
.venv/bin/pip install -r environment/requirements-gaussianx.txt   # also the programs in code/src/
julia --project=environment/julia -e 'using Pkg; Pkg.instantiate()'   # also the samples
```

`requirements.txt` is the main specification. `requirements-gaussianx.txt` adds to it. Both pin their packages. Run all scripts from this folder with `.venv/bin/python`. Python 3.14 was used on macOS (Apple silicon).

The samples were computed with Julia 1.11.7 and SpinMonteCarlo.jl 1.2.2. `environment/julia/Project.toml` accepts only this version of the package. `environment/julia/Manifest.toml` pins the packages that it needs. It was made later with Julia 1.11.7, because the original run recorded only the two versions above. Another version of Julia can give other random numbers. If the command `julia` starts another version, set the variable `JULIA` to the path of Julia 1.11.7 before starting `code/src/sample.py`.
