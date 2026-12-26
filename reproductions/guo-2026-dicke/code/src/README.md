# Programs

`explicit_oscillator.py`, `read_source_data.py` and `digitize_couplings.py` need only the packages of `environment/requirements.txt`. The other four programs use [gaussianx](https://github.com/LionSR/gaussianx) (`environment/requirements-gaussianx.txt`). Every program prints its options with `--help`. The tables that they produce are in `data/`, so the figures and checks do not need them.

| Program | Computes | Table | Cost |
|---|---|---|---|
| `read_source_data.py` | collects the measured values and the published curves from the released files | `reference.csv`, `second60.csv`, `detunings.csv`, `crystal200.csv` | seconds |
| `digitize_couplings.py` | reads the couplings of the single ions from the images in the paper | `calibration60.csv`, `map200.csv` | seconds |
| `grouped_echo.py` | one, two and three groups, approximate treatment of the vibration | `echo.csv`, `checks.csv` | 1 min, checks 2 min |
| `explicit_oscillator.py` | the same groups without the approximation, for four sets of inputs. With `--fit` it finds the inputs of the published curves, and with `--rounding` it changes every printed input by half of its last digit | `explicit.csv`, `published_inputs.csv`, `rounding.csv` | 10 min, fits up to 3 min, rounding 1 min |
| `explicit_endpoint.py` | two groups at 4 ms without the approximation, by another method | `fock.csv` | 1 min |
| `individual_echo.py` | one site for every ion | tables in `individual/` | 15 s for each trace of 60 ions, 1 min for 200 ions |
| `truncated_wigner.py` | the same model with random classical trajectories, and fits of its inputs to both measurements | `early.csv`, `fits.csv`, `fitted_curves.csv` | test 2 min, `early` and `curves` 7 min each, fits 4 to 7 min on a GPU for each measurement and each assumption about the phases |

The two approximate methods are the classes `ClusteredDicke` and `SiteDicke` of `gaussianx.tn`. Their tests compare small systems with independent exact solutions ([groups](https://github.com/LionSR/gaussianx/blob/a097f8b82543826748cbfefbbfd6ff4d87f18d6e/test/tn/test_clustered_dicke.py), [single ions](https://github.com/LionSR/gaussianx/blob/a097f8b82543826748cbfefbbfd6ff4d87f18d6e/test/tn/test_site_dicke.py)).

## Try it

The first command solves the models with one and two groups exactly for the printed inputs. It takes ten seconds and prints the largest change against `data/explicit.csv`, which is below $10^{-9}$. The second command calculates the first three times for 60 individual couplings. It takes about 15 s and writes the first three rows of `data/individual/zero_y_b4_s4_k6_n17_dt0.25.csv`, up to rounding and the code of the run.

```sh
.venv/bin/python code/src/explicit_oscillator.py --inputs printed --groups 1 2 --output runs/try.csv
.venv/bin/python code/src/individual_echo.py --samples 3
```

## Full runs

All tables go to `runs/`. The programs that use gaussianx also store their runs there and do not repeat them.

```sh
.venv/bin/python code/src/grouped_echo.py
.venv/bin/python code/src/grouped_echo.py --action checks
.venv/bin/python code/src/explicit_oscillator.py
.venv/bin/python code/src/explicit_oscillator.py --fit 1
.venv/bin/python code/src/explicit_oscillator.py --fit 2
.venv/bin/python code/src/explicit_oscillator.py --rounding 2
.venv/bin/python code/src/explicit_endpoint.py
for initial in x y plus_x plus_y; do
  for pattern in zero group3 curves; do
    .venv/bin/python code/src/individual_echo.py --pattern $pattern --initial $initial
  done
done
for initial in x y; do
  for pattern in two three; do
    .venv/bin/python code/src/individual_echo.py --pattern $pattern --initial $initial
  done
done
for initial in x y plus_y; do
  for pattern in map200 map200_opposite; do
    .venv/bin/python code/src/individual_echo.py --pattern $pattern --initial $initial --samples 13 --spacing 0.375 --steps 6
  done
done
```

The random trajectories. The fits can be split over jobs with `--measurements first` or `second` and `--phases 1`, `0` or `-1`. `curves` reads the fitted inputs from `data/fits.csv`.

```sh
.venv/bin/python code/src/truncated_wigner.py check
.venv/bin/python code/src/truncated_wigner.py early
.venv/bin/python code/src/truncated_wigner.py fit
.venv/bin/python code/src/truncated_wigner.py curves
```

The last time with other numerical settings, for 60 and for 200 ions:

```sh
.venv/bin/python code/src/individual_echo.py --samples 2 --spacing 4 --steps 64 --bond 8
.venv/bin/python code/src/individual_echo.py --samples 2 --spacing 4 --steps 64 --krylov 10
.venv/bin/python code/src/individual_echo.py --samples 2 --spacing 4 --steps 128
.venv/bin/python code/src/individual_echo.py --pattern map200 --samples 2 --spacing 4 --steps 64
.venv/bin/python code/src/individual_echo.py --pattern map200 --samples 2 --spacing 4 --steps 64 --bond 6
```

The tables with measured, published and digitized values need the [released files](https://doi.org/10.6084/m9.figshare.31307455.v6) and the PDF of [arXiv:2603.27627v3](https://arxiv.org/abs/2603.27627v3), which are not part of this folder. `data/README.md` names their checksums. The folder `60ions_final` is inside the released archive, `Fig2` is its folder for Fig. 2 with the two folders `60ions...`, and `raw` is the content of the archive raw.rar in its folder for Fig. 9.

```sh
.venv/bin/python code/src/read_source_data.py 60ions_final .
.venv/bin/python code/src/read_source_data.py --second Fig2 .
.venv/bin/python code/src/read_source_data.py --shots raw .
.venv/bin/python code/src/digitize_couplings.py 2603.27627v3.pdf > calibration60.csv
.venv/bin/python code/src/digitize_couplings.py --fig6 2603.27627v3.pdf > map200.csv
```

## Settings

**Echo.** For every evolution time the state evolves over the first half with the full push and over the second half with the opposite sign of its constant part. The first halves of all times are shared.

**Groups.** `grouped_echo.py` uses 192, 24 and 24 Runge-Kutta steps in 0.125 ms and bond dimensions of 1, 31 and 21 between the groups, for one, two and three groups. These bond dimensions are the largest possible ones. One group needs the smaller steps, because 24 steps would change the mean spin by up to 0.03.

**Groups without the approximation.** `explicit_oscillator.py` uses 256 levels of the vibration and one step of fourth order in 0.125 ms. The last five levels hold at most $10^{-8}$ of the population. `explicit_endpoint.py` uses 24 to 128 levels, and from 64 levels on the first six digits of the total spin do not change.

**Random trajectories.** `truncated_wigner.py` uses 512 random starts and five Runge-Kutta steps in 0.125 ms. The curves in `fitted_curves.csv` are averages over ten new sets of 512 starts. The seeds are fixed.

**Individual couplings.** `individual_echo.py` uses a bond dimension of 4, four steps in 0.125 ms and six Krylov vectors. With 200 ions it uses six steps in 0.1875 ms. The couplings of the 200 ions are the product of the light shift and the vector of the vibration, scaled to the printed mean of 0.13 kHz.
