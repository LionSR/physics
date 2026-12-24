# Programs

The program uses [gaussianx](https://github.com/LionSR/gaussianx) and QuSpin (`environment/requirements-gaussianx.txt`). It prints its options with `--help`. The table that it produces is in `data/`, so the figures and checks do not need it.

| Program | Computes | Table | Cost |
|---|---|---|---|
| `sectors.py` with `--method ed` | exact solution on twelve sites, for every number of atoms and 119 temperatures | `canonical.csv.gz` | 550 core hours |
| `sectors.py` with `--method exchange` | the same with the spin-projected superpositions | the same table | 10 core hours |
| `sectors.py` with `--method real20` | the same with the real-time superpositions | the same table | 10 core hours |
| `sectors.py` with `--method tdvp` | the same with the single determinants | the same table | 0.7 core hours |

The approximations are in the library modules `gaussianx.models.hubbard_thermal`, `gaussianx.models.hubbard_subspace` and `gaussianx.observable.thermal`, and `gaussianx.ed` passes the Hamiltonian to QuSpin. `code/figure-reproduction/compare.py` combines the numbers of atoms at the measured density. It needs neither library.

## Try it

Without options the program repeats all four calculations for two atoms at all temperatures and compares them with the stored table. This takes less than a minute on a laptop, including the compilation.

```sh
.venv/bin/python code/src/sectors.py
```

It prints the largest absolute difference of $\ln Z_N$ and the correlations for every calculation. It should be below $10^{-8}$. The run stops with an error if a difference is larger than $2\times10^{-6}$ for the superpositions or $10^{-8}$ for the others.

## Full runs

The complete calculation consists of 393 independent parts: 133 for the exact solution, 74 for the spin-projected superpositions, 161 for the real-time superpositions and 25 for the single determinants. It needs a cluster. Each task of a job array computes one shard, which contains several parts or none, because the parts are assigned by an identifier. The numbers of tasks are examples.

```sh
.venv/bin/python code/src/sectors.py --full --method exchange --shard $SLURM_ARRAY_TASK_ID 74
.venv/bin/python code/src/sectors.py --full --method ed --shard $SLURM_ARRAY_TASK_ID 133
```

After all shards of the four calculations have finished, the next command compares them with the stored table. With `--output runs/canonical.csv.gz` it writes a new table instead.

```sh
.venv/bin/python code/src/sectors.py --full
```

The largest matrix of the exact solution is complex and has the dimension 60,984. It takes 60 GB of memory, and its diagonalization needs several times as much and a LAPACK library with 64-bit integers.

## Settings

**All calculations.** The interaction is $U/t=6.5$ and the lattice repeats after $(2,-2)$ and $(3,3)$. The temperatures are the 119 published ones. Arrangements that are related by a symmetry are calculated once and counted with their number. All numbers are in double precision.

**Exact solution.** The blocks have fixed numbers of atoms in both spin states and a fixed momentum. For equal numbers of both spin states they also have a fixed symmetry under spin reversal. All levels are kept.

**Single determinants.** The steps in imaginary time are at most $1/(32t)$. They end at the 228 temperatures of `data/mesh.csv`, so another table gives slightly different steps.

**Real-time superpositions.** The 20 determinants have intervals of $0.05/t$, with four Runge–Kutta steps in each.

**Spin-projected superpositions.** The ten determinants from the evolution in imaginary time have intervals of $0.1/t$, with four Runge–Kutta steps in each. For every pair of neighbouring opposite spins on singly occupied sites, the arrangement with these two spins exchanged evolves to the imaginary time $0.5/t$. The sum contains arrangements with equal numbers of both spins, or with one more spin up for odd $N$, and a projected state with total spin $S$ counts $2S+1$ times. The correlation is $\frac43\langle\mathbf S_i\cdot\mathbf S_j\rangle$, which equals $4\langle S^z_iS^z_j\rangle$ for a state without a preferred direction.

**Both superpositions.** Eigenvectors of the overlap matrix are left out if their eigenvalue is below $10^{-10}$ of the largest one. The initial arrangement is always kept.

**More than twelve atoms.** For the exact solution and both superpositions the program uses the symmetry between holes and doublons. The correlations for $24-N$ and $N$ atoms are equal, and the energies differ by $U(12-N)$.
