# Programs

| Program | Computes | Output | Cost |
|---|---|---|---|
| `workbook.py` | reads the measured and published correlations from the source data of the journal | `published_tables.csv` | seconds |
| `figure_values.py` | reads the other measured and published values from six vector graphics | `published_figures.csv` | seconds |
| `density_map.py` | reads the mean density of the 109 sites from a map | `published_density.csv` | seconds |
| `images.py` | correlations in the samples of the tensor network | `tensor_network.csv`, `evaluation.csv`, `other_states.csv`, `network_4x4.csv` | 30 seconds |
| `lattice.py` | couplings during the preparation, from the published depths of the lattice | printed | a second |
| `columns.py` | exact terms of the Hamiltonian across the chains, and the hopping over two chains | `two_chain_hopping.csv` | seconds |
| `complete_model.py` | complete Hubbard model against three Hamiltonians without doubly occupied sites, up to nine sites | `complete_model.csv` | 1 minute on 72 cores |
| `exact_lattice.py` | exact correlations and energies on 4 × 4 sites | `exact_4x4.csv` | 3 minutes on 72 cores |
| `virtual_pairs.py` | images in which the virtual hops across the chains are visible, up to 12 sites | `virtual_pairs.csv` | 2 minutes on 72 cores |
| `preparation.py` | preparation in real time and thermal states, up to 16 sites | one file for every run | from seconds to 40 minutes on 72 cores |
| `freezing.py` | preparation and freezing with the complete Hubbard model, 3 × 3 sites | one file for every run | 8 minutes on 72 cores |
| `preparation_table.py` | tables from the output of the last two programs | `preparation.csv`, `small_lattices.csv`, `freezing.csv` | seconds |

The first lines of every program explain its method, its arguments and its units. The setup is in `environment/README.md`. All results go to the folder that is given as an argument.

## Measured and published values

After downloading the workbook and the dissertation and unpacking the source files of the preprint, all named in `data/README.md`:

```sh
mkdir -p runs/tables
.venv/bin/python code/src/workbook.py 41586_2024_8270_MOESM2_ESM.xlsx runs/tables
.venv/bin/python code/src/figure_values.py SI_2.pdf SI_3.pdf SI_6.pdf SI_10.pdf SI_13.pdf SI_Ly4_tau1.24_v0.pdf runs/tables
.venv/bin/python code/src/density_map.py Bourgund_Dominik.pdf runs/tables
```

They check the version of the files. The last two need `pdftocairo` and `pdfimages` from [Poppler](https://poppler.freedesktop.org).

## Tensor network

```sh
.venv/bin/python code/src/images.py runs/tables
```

The samples in `data/samples` come from states that were calculated with the fermionic tensor networks of [netketx](https://github.com/LionSR/FeedforwardTNS), a library for variational Monte Carlo. This part of the library is not released yet, so the states cannot be repeated from this folder. They are preliminary and will be replaced by final ones, together with the version of the library. The folder contains all states that the report uses. The evolution in imaginary time has steps of $0.025/t_x$. The contraction for the sampling keeps 32 states per bond, 48 for $D=24$, and 64 in two tests (`chi64` in the name). The chemical potentials are $0.60t_x$ to $1.35t_x$. In the model with the hopping a potential of $\mp0.045t_x$ gives the higher and the lower chains nearly the same density. The number of Markov chains is 256 on 12 × 12 sites and 1024 on 4 × 4 sites, with 16 samples each and five sweeps between two samples. Before the first sample 100 sweeps were discarded, and 60 for the states with the exchange only and $D=16$ on 12 × 12 sites. `data/network_energy.csv` was calculated from the states on 4 × 4 sites together with the samples.

The states at one temperature were sampled with the same random numbers, so their sampling errors are not independent. The programs treat them as independent. In a separate test, in which the same groups of Markov chains were left out in all states at once, the error of a mean over the states changed by a factor between 0.9 and 1.25.

## Exact calculations on small lattices

```sh
.venv/bin/python code/src/columns.py runs/tables/two_chain_hopping.csv
.venv/bin/python code/src/complete_model.py runs/tables/complete_model.csv
.venv/bin/python code/src/exact_lattice.py runs/tables/exact_4x4.csv 16 24
.venv/bin/python code/src/virtual_pairs.py runs/tables/virtual_pairs.csv 128 24
```

The last two numbers are the random vectors and the parallel processes.

The runs of the preparation have names from which `preparation_table.py` reads the lattice, the position of the higher chains, the temperature of the start and the option. For 4 × 3 sites with the first chain higher they are

```sh
mkdir -p runs/preparation
.venv/bin/python code/src/preparation.py ramp 4 3 0 0.15 runs/preparation/r43_h0_T0.15.npz workers=36
.venv/bin/python code/src/preparation.py ramp 4 3 0 0.15 runs/preparation/r43_h0_T0.15_slower4.npz workers=36 slower=4
.venv/bin/python code/src/preparation.py ramp 4 3 0 0.15 runs/preparation/r43_h0_T0.15_freeze1.npz workers=36 freeze=1
.venv/bin/python code/src/preparation.py thermal 4 3 0 runs/preparation/q43_h0.npz workers=36
.venv/bin/python code/src/preparation.py thermal 4 3 0 runs/preparation/q43_h0_factor0.65.npz workers=36 factor=0.65
.venv/bin/python code/src/freezing.py 3 3 0 0.15 runs/preparation/f33_h0_T0.15.npz 12
.venv/bin/python code/src/preparation_table.py runs/preparation runs/tables
```

All runs behind the tables:

| Lattice | Position of the higher chains | Start | Options |
|---|---|---|---|
| 3 × 3, 4 × 3, 5 × 3 | 0 and 1 | 0.15 and 0.20 | ramp without options, thermal |
| 4 × 4 | 0 | 0.15 and 0.20 | ramp with `vectors=6`, thermal |
| 3 × 3, 4 × 3 | 0 and 1 | 0.15 | `slower=4`, `freeze=1` |
| 4 × 3 | 0 and 1 | | thermal with `factor=0.65` and `factor=1.3` |
| 3 × 3 | 0 and 1 | 0.15 | `direct=1` for the ramp and thermal, `freezing.py` |
| 3 × 3 | 0 | 0.15 | `tilt=50`, `tilt=100`, `tilt=200` |

The thermal states on 5 × 3 sites have `vectors=32`, the others the default of 16 random vectors. Set the number of threads of every process (`OMP_NUM_THREADS`) so that processes and threads together use the available cores.
