# Programs

The programs use [gaussianx](https://github.com/LionSR/gaussianx) (`environment/requirements-gaussianx.txt`), except `extract.py`, which needs only NumPy. Every program prints its options with `--help`. The tables that they produce are in `data/`, so the figures and checks do not need them.

| Program | Computes | Table | Cost |
|---|---|---|---|
| `circuit.py` | the circuit acting on an exact state, used by the programs below | | |
| `run.py` | all circuits on the two lattices of 16 sites, for every choice of the boundaries and every number of up electrons | `circuits.csv`, `displacements.csv`, `prepared.csv` | 72 points, the largest of them two hours and 31 GB of memory on eight cores |
| `check_quspin.py` | the circuits with two and three steps on eight sites, compared with QuSpin | `quspin_check.csv` | half a minute |
| `extract.py` | reads the released data and the vector graphics of the paper | `measured.csv`, `pair_map.csv`, `angles.csv`, `published_exact.csv`, `published_steps.csv` | a second, after a download of 3.6 MB |

The rotation of the orbitals is `gaussianx.fock.apply_orbital_lift`, which acts on the state without building a matrix for all configurations. The pair correlations are `ExactKet.pair_correlations` from `gaussianx.vqs.exact_sector`. Both need the version of gaussianx that `environment/requirements-gaussianx.txt` pins, or a later one.

## Try it

This command runs the circuits with two and three steps on eight sites, for all four choices of the boundaries. It calculates every pair correlation a second time with QuSpin and prints the largest difference, about $3\times10^{-15}$ in 128 sets of correlations.

```sh
.venv/bin/python code/src/check_quspin.py
```

## Released data

These commands download the files, check their MD5 sums and write the five tables to `runs/extracted`. The option `-I` keeps Python from importing anything from the current folder.

```sh
mkdir -p runs/source runs/figures
for name in generating_code guppy_circuits csv_files shots_and_analysis; do
  curl -fL -o runs/source/$name.zip "https://zenodo.org/records/17483197/files/$name.zip?download=1"
done
for name in eta_stag_mitigated fermioniq_composite psd-2-1 psd-2-2 psd-2-3 psd-2-4 psd-2-5 psd-2-6 psd-2-7 psd-2-8; do
  curl -fL -o runs/figures/$name.svg "https://arxiv.org/html/2511.02125v3/$name.svg"
done
.venv/bin/python -I code/src/extract.py --source runs/source --figures runs/figures --output runs/extracted
```

## Full runs

The scan needs a cluster. Every point is one lattice, one choice of the boundaries and one number of up electrons. The first command runs in every task of a job array with 72 tasks. A hash of the settings assigns the points to the tasks, so a task may get several points or none. Every finished point is stored and not computed again. The last command collects all points. Without `--output` it writes to `data/`.

```sh
.venv/bin/python code/src/run.py --shard $SLURM_ARRAY_TASK_ID 72
.venv/bin/python code/src/run.py --table --output runs/tables
```

The preparation of the state mixes all numbers of up electrons, so every point needs at least 9.6 GB of memory. After it, each part evolves on its own.

## Settings

**State.** The calculation uses double precision and no truncation. The part with eight up electrons has $12870^2=1.7\times10^8$ amplitudes. The parts with $k$ and $16-k$ up electrons contribute equally to the averages, so `run.py` calculates nine of the 17.

**Circuits.** The pulse has the length $0.75/t$ and is divided into 2, 3, 4, 6, 12 or 24 steps, with the light on and off. For two steps the hopping is that of the released program, and for more steps the exact average of $e^{iA(s)}$ over every step. After the pulse the same number of steps follows without a field. The circuits with 2, 12 and 24 steps are also calculated with the field along $x$, up to the end of the pulse, and those with 2 and 12 steps with the opposite sign of the hopping after the pulse.

**Boundaries.** Each of the two periods is periodic or antiperiodic. The averages are the mean of the four combinations, as in the experiment.
