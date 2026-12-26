# Programs

The programs need `environment/requirements-gaussianx.txt`, and the samples also need Julia (`environment/README.md`). The tables that they produce are in `data/`, so the figures and checks do not need them. Raw samples are not included.

| Program | Computes | Table | Cost |
|---|---|---|---|
| `loops.jl` | one Markov chain of the Heisenberg model with loop updates, by SpinMonteCarlo.jl, started by `sample.py` | | |
| `sample.py` | the plan of all chains, and the correlations with and without virtual hops with their errors | `spin.csv`, `errors.csv`, `thermometer.csv` | 4.3 core hours with all tests |
| `workbook.py` | reads the measured and published values from the source data of the journal | `source.csv`, `published_simulations.csv` | seconds |

`sample.py` uses [gaussianx](https://github.com/LionSR/gaussianx) for the correction by virtual hops (`gaussianx.models.hubbard_exchange.spin_products`), the diagnostics of the chains and the storage of the runs. The Monte Carlo samples themselves do not depend on it. `code/figure-reproduction/compare.py` calculates the same correction with a few lines of NumPy.

## Try it

One of the 240 chains, with 512 spins at the temperature of the experiment, takes about ten seconds on a laptop after Julia has compiled the package.

```sh
.venv/bin/python code/src/sample.py --shard 161 240 --root runs/small
```

It prints the correlation of nearest neighbours, for example `C(1) = -0.4466(11)`. The value for 2,048 spins in `data/spin.csv` is $-0.4459$.

## Full runs

Each task of a job array computes one shard. Finished chains are not repeated. The last command averages all 240 chains.

```sh
.venv/bin/python code/src/sample.py --shard $SLURM_ARRAY_TASK_ID 240
.venv/bin/python code/src/sample.py --output runs/tables
```

The measured values, after downloading the two workbooks named in `data/README.md`:

```sh
.venv/bin/python code/src/workbook.py 41586_2025_9112_MOESM2_ESM.xlsx 41586_2025_9112_MOESM10_ESM.xlsx runs/tables
```

## Settings

**Lattice.** The square lattice has periods $(L,L)$ and $(L,-L)$ and $2L^2$ spins. $L=32$ gives 2,048 spins and $L=16$ gives 512. The boundaries are periodic.

**Chains.** Every temperature and lattice has eight independent chains with 4,096 measured updates. The four temperatures 0.046, 0.1, 0.15 and 0.25 use both lattices and 1,024 updates of warm-up. The other 22 temperatures use 2,048 spins only, with 4,096 updates of warm-up up to $T/t=0.04$, 2,048 up to 0.08 and 1,024 above. These are 32 chains with 512 and 208 with 2,048 spins. The seeds are fixed.

**Averages.** The chains visit all magnetizations. The correlations are averages over the independent flips of all loops, over all positions and over the symmetries of the square. Errors come from the scatter of the eight chains, after all other quantities have been calculated for each chain.

**Cost.** The final 240 chains and short tests took 4.3 core hours. This includes 1,036 seconds of runs that failed for technical reasons.
