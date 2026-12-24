# Code

| Folder | Content |
|---|---|
| [`figure-reproduction/`](figure-reproduction/README.md) | One script per figure and table, and the claim checks. Reads `data/` only. |
| [`regenerate/`](regenerate/) | One script per group of tables in `data/`. Each compares a few new entries with the shipped table, or recomputes the whole table with `--all`. |
| [`hdlines/`](hdlines/) | The Python package that both use. |
| [`cpp/`](cpp/) | Three programs in C++17: random model, exact sampler at U = 0, state vectors. `make -C code/cpp` compiles them. |

Modules of `hdlines`:

| Module | Content |
|---|---|
| `lattice.py` | bonds, constrained pairs, shortest paths, the line of Eq. (1) |
| `circuit.py` | initial states, hopping matrix, Trotter circuit and continuous propagator |
| `random_model.py` | random bitstrings with given local values (Methods, "Random bitstrings") |
| `reweighting.py` | reweighting of measured shots, Eq. (3) |
| `dimers.py` | exact sampling at U = 0 (Methods, "Exact lines at U = 0") |
| `contrast.py`, `path_bonds.py` | string contrast, Eq. (5), and bonds on and away from a path |
| `state_vector.py` | circuits for the state-vector program |
| `open_lattice.py` | small open lattices with two holes and singlets, and all arrangements of the pairs |
| `torus.py` | the trapped-ion lattice: lines, closed loops, shuffling of the sites, Trotter circuit, exact samples at U = 0 |
| `small_systems.py` | checks with exact diagonalization and enumeration |
| `zenodo.py` | download and reading of the published data |
| `tables.py`, `paths.py` | CSV files and folders |

All commands run from the folder of this paper with `.venv/bin/python`, see [`environment/README.md`](../environment/README.md).

Times of the scripts in `regenerate/` on a laptop. "Raw data" says when a script needs the downloaded files of [`data/README.md`](../data/README.md): always (`yes`), only with `--all`, or never (`no`). The default runs were timed with two cores. They start up to four processes, see `--workers`.

| Script | Raw data | Default | `--all` |
|---|---|---|---|
| `published_lines.py` | arXiv source | 2 s, the whole table | |
| `local_values.py` | yes | 10 s | 45 core minutes |
| `random_lines.py` | no | 1 min with four processes | seven core hours |
| `measured_lines.py` | yes | 7 s | 25 min with two processes |
| `raw_excess.py` | yes | 8 s | 2 min with four processes |
| `string_contrast.py` | yes | 46 s | 35 min with two processes |
| `exact_lines.py` | no | 2 min | 35 core hours |
| `trapped_ion.py` | only `--all` | 36 core minutes, 3 min on 14 cores | 23 core hours |
| `trapped_ion_doublons.py` | yes | 10 s, the whole table | |
| `clusters.py` | no | 2 min with four threads | 17 core hours, without the state vectors |
| `open_lattice.py` | no | 1 min with four processes | seven core hours, without the state vectors |
| `arrangements.py` | no | 25 s | five core hours |
| `small_tori.py` | no | 1 min | half a core hour |
| `trotter_doublons.py` | no | 2 min, all rows for 12 sites | |

The state vectors on 20 sites run only with `--state-vectors`:

| Script | Runs | Memory | Time |
|---|---|---|---|
| `open_lattice.py --state-vectors` | eight: three states at U = 4 and one at U = 8, with and without flux | 230 GB | 45 to 64 minutes for each run on 72 cores, about 500 core hours in total |
| `clusters.py --state-vectors` | eight: four clusters at U = 4, with and without the initial pair | 300 GB | 48 to 94 minutes for each run on 72 cores, about 600 core hours in total |
| `trotter_doublons.py --state-vectors` | 26 for the 5 x 4 cluster at U = 4, with and without the initial pair: four in continuous time with two time steps and 22 of the circuit, one for each time | 300 GB | on 72 cores 49 to 108 minutes for a run in continuous time and 27 minutes for a circuit, about 1,100 core hours in total |

The number of threads is set to 72 in these scripts.

To recompute the tables of the open lattice or of the clusters completely, run the script once with `--state-vectors` and once with `--all`. The second run keeps the rows of the first in `code/regenerate/generated/`. The random models and the figures read the tables in `data/`. To base them on new state vectors, copy the complete generated tables to `data/` after both runs and repeat the run with `--all`.

`--workers` sets the number of processes. On a machine with many cores set `OMP_NUM_THREADS=1`, because otherwise the matrix products of these processes compete for the cores. The exact sampler starts one thread for every group of chains; the environment variable `MAX_THREADS` limits how many of them run at the same time and does not change the samples.
