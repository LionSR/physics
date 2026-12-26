# Programs

The sampling program uses [gaussianx](https://github.com/LionSR/gaussianx) (`environment/requirements-gaussianx.txt`). Every program prints its options with `--help`. The tables that they produce are in `data/`, so the figures and checks do not need them. The chains themselves are not included.

| Program | Computes | Table | Cost |
|---|---|---|---|
| `sample.py` | both versions of the mixture of Gaussian states for the five lattices | `estimates.csv`, `cuts.csv` | 34 core hours |
| `time_step.py` | effect of the finite step in imaginary time | | 1 minute |
| `measurements.py` | extracts the measured values from the source data of the journal, with the standard library alone | `measurements.csv` | seconds |
| `figure2d.py` | reads the structure factors from the vector graphics of the paper, with the standard library alone | `published_cuts.csv` | seconds |

The sampler itself is `gaussianx.models.hubbard_sampling`, and the evolution of the determinants is `gaussianx.models.hubbard_thermal.imaginary_path`. `sample.py` takes the parameters of the lattices, the symmetry of the displacements and the Fourier transform from `code/figure-reproduction/compare.py`, so the calculation and the comparison use the same definitions.

## Try it

Two short chains for $t'/t=0.97$ take about a minute on a laptop, including the compilation. They show that the program runs. Their time step is coarser than in the full run, and they are too short for a comparison.

```sh
.venv/bin/python code/src/sample.py --short --root runs/short --output runs/short
```

The command writes `runs/short/estimates.csv` and `runs/short/cuts.csv`. The correlation of axial neighbours is about $-0.14$ with a fixed spin axis and $-0.055$ in the averaged mixture.

The test of the time step has no options. It takes about a minute.

```sh
.venv/bin/python code/src/time_step.py
```

## Full runs

The full calculation consists of 60 pairs of chains. Each task of a job array computes one shard, and the last command pools the chains. The number of tasks is an example.

```sh
.venv/bin/python code/src/sample.py --shard $SLURM_ARRAY_TASK_ID 15
.venv/bin/python code/src/sample.py --output data
```

Another processor can round differently and then gives different chains. The averages should agree within the statistical errors, which we have not tested.

To repeat the import of the measured values, download the file that `data/README.md` names. The program checks its checksum.

```sh
.venv/bin/python code/src/measurements.py 41586_2023_6280_MOESM1_ESM.csv data/measurements.csv
```

The structure factors come from a figure in the source of the paper.

```sh
curl -L -o source.tar.gz https://arxiv.org/e-print/2212.13983v2
tar -xzf source.tar.gz fig2_v2.12.pdf
.venv/bin/python -I code/src/figure2d.py fig2_v2.12.pdf data/published_cuts.csv
```

## Settings

All chains have 64 atoms on 8 × 8 sites with periodic boundaries. The number of up spins can change. Each lattice has 12 chains that start from alternating spins and 12 that start from a random distribution. A chain discards 4,096 proposals and measures the next 16,384. The evolution to half the inverse temperature has steps of at most 1/32 in units of the inverse hopping, in double precision.

A proposal changes the distribution of the atoms over the sites and spin states. A quarter of the proposals turns two single atoms into a pair and an empty site or the reverse, a quarter flips clusters of spins, a tenth flips a single spin, and the others move atoms and spins, most of them with the help of an approximate energy. Every proposal is accepted or rejected such that the states appear with their weights in the mixture, so these choices affect the efficiency and not the result.
