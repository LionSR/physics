# Programs

| Program | Purpose | Cost for 60 sites and 30 steps |
|---|---|---|
| `moments.py`, `moments.cc` | occupations and pairs from compressed Majorana moments | rank 96: 2.6 s, rank 384: 92 s on one core |
| `circuit.py` | the circuit on short chains with ffsim, free fermions, local windows. `circuit.py symmetry` tests the theorem of `supplementary/symmetry.md` in a few seconds | exact states of 16 sites: 4 min on 72 cores |
| `timing.py`, `windows.cc` | times of both solvers on one core. `windows.cc` evolves the windows in single precision | windows of 14 sites: 7.1 s on one core |
| `controls.py` | windows for free fermions and alternating phases, comparison with continuous time | 5 min on one core |
| `transverse.py`, `transverse.cc` | independent reference: contraction along the chain, compressed in time | rank 320: about 1 h on 12 cores, 3 GB |
| `processor.py` | reads the published measurements (not included) after checking their SHA-256 | |
| `tables.py` | lists all runs, scores them and writes `data/` | |

One run, from the folder of this paper after the setup in `environment/README.md`:

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python code/src/moments.py 60 -0.4 96 out.npz
```

The arguments are the number of sites, the phase phi = U dt, and the rank. `out.npz` contains `projected`, an array [step, p, q] of <n_p n_q> with the occupations on the diagonal and the modes ordered up, down at site 0, up, down at site 1, and so on.

All tables from the beginning (about 500 core hours, most of them for the transverse contraction):

```sh
mkdir -p runs
.venv/bin/python code/src/tables.py commands runs > commands.txt   # one independent run per line
.venv/bin/python code/src/tables.py write runs Archive.zip         # after all of them
```

`Archive.zip` holds the measurements and has to be downloaded from the address in `processor.py`. `timing.py` and `controls.py` write the remaining tables. The times were measured on an otherwise idle node.

The sign of the phase does not matter. The runs behind the tables used negative phases, as the experiment.
