# Programs

The programs use [gaussianx](https://github.com/LionSR/gaussianx) (`environment/requirements-gaussianx.txt`). Every program prints its options with `--help`. The tables that they produce are in `data/`, so the figures and checks do not need them. Raw samples are not included.

| Program | Computes | Table | Cost |
|---|---|---|---|
| `observables.py` | selects the bonds next to dopants and averages them over the symmetries of the lattice, used by the programs below | | |
| `sample.py` | thermal equilibrium: determinant quantum Monte Carlo for all points of a plan | | 5,100 core hours |
| `trajectories.py` | mixture of Gaussian states at fixed particle number | | 640 core hours, 200 of them for the final runs |
| `reduce.py` | pools the stored chains of every point, with jackknife errors | `points.csv`, `unsigned.csv` | seconds |
| `exact.py` | compares the sampler with exact diagonalization on 3 × 3 sites by QuSpin | `exact.csv` | 32 core hours with its samples |

The sampler itself is `gaussianx.models.hubbard_paths`, and the correlations next to dopants are `gaussianx.observable.microscope.ChargedBonds` and `occupation_patterns`. The mixture uses `gaussianx.models.hubbard_sampling`.

## Try it

Four short chains on 6 × 6 sites take half a minute on a laptop, including the compilation. They show that the programs run, but their errors are large.

```sh
cat > small-plan.csv <<'END'
size,beta,mu,dt,chains,warmup,sweeps,batches
6,2.0,1.5,0.1,4,100,500,1
END
.venv/bin/python code/src/sample.py --plan small-plan.csv --root runs/small
.venv/bin/python code/src/reduce.py --root runs/small --output runs/small.csv
```

## Full runs

The samples need a cluster. Each task of a job array computes one shard, and `reduce.py` pools whatever has finished. The numbers of tasks and workers are examples.

```sh
PJRT_NPROC=1 .venv/bin/python code/src/sample.py --shard $SLURM_ARRAY_TASK_ID 440 --workers 72
.venv/bin/python code/src/trajectories.py --shard $SLURM_ARRAY_TASK_ID 42 --workers 24
.venv/bin/python code/src/reduce.py
.venv/bin/python code/src/reduce.py --root runs/kinetic-magnetism-trajectories --output data/unsigned.csv --unsigned
```

The comparison with exact diagonalization:

```sh
PJRT_NPROC=1 .venv/bin/python code/src/sample.py --plan data/exact-plan.csv --workers 72
.venv/bin/python code/src/exact.py --workers 24 --output data/exact.csv
```

## Settings

**Thermal equilibrium.** The plan has 406 points in 440 batches of 72 chains, 31,680 chains in total, on 6 × 6 and 8 × 8 sites. The eight temperatures lie between $T/t=0.2$ and 0.5. The time steps are 0.05 and 0.1, or 0.045 and 0.09 at $T/t=0.44$. Each chain has 500 sweeps of warm-up and between 2,000 and 100,000 measured sweeps. All chains have $t'/t=0.14$ and $U/t=11.2$, except twelve batches at $U/t=10.8$ and 11.6. 142 batches contain $t''/t=-0.027$, the others $t''=0$.

**Fits.** `code/figure-reproduction/compare.py` uses 359 of the 406 points. It leaves out the 12 points with another $U$, 29 points with a mean sign below ten standard errors, where the ratio of two averages is not reliable, and six points at half filling and $T/t<0.23$, where the two spin components differ. The 29 points lie at $T/t\le0.29$ and mostly at large doping. Among 1,512 choices for the orders of the polynomials the script uses the one with the lowest $\chi^2+2k$, summed over all quantities, where $k$ is the number of parameters. The temperatures of the settings scatter around the smooth curve by $0.008t$.

**Mixture of Gaussian states.** Each of 21 even particle numbers from 44 to 84 has 24 runs of two chains on the 8 × 8 torus, with 2,048 updates of warm-up, 8,192 measured updates and a time step of at most 1/32. The temperatures follow the smooth curve within $0.003t$. At half filling the correlation of nearest neighbours is $-0.41$ along the axis of the initial spins and $-0.01$ perpendicular to it. The average over all directions of the axis uses the weights 1/3 and 2/3 for the pair correlations, and a quadrature that is exact for the patterns of four spins.
