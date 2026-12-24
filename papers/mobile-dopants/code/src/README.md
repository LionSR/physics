# Programs

Every program prints its options in the docstring. Raw outputs are not included. `tables.py` and `collect.py` turn them into tables. The other programs named in the column Table write theirs directly.

## One hole at large U (`environment/requirements.txt`)

| Program | Computes | Table | Cost |
|---|---|---|---|
| `hole.py` | lattices, second-order Hamiltonian, thermal evolution and observables, used by the programs below | | |
| `frame.py` | Eq. (3): the transformation to the frame of the hole, on all hops of a small torus | | seconds |
| `one_determinant.py` | hopping energy of one Gaussian state in the frame of the hole, and its derivative | `one_determinant.csv` | seconds |
| `second_order.py` | the model of `hole.py` against the Hubbard model on 8 sites for growing U | `second_order.csv` | 2 min |
| `truncated.py` | thermal averages with a limited number of hops and exchanges | `truncated.csv` | 12 sites 5 min on one core, 16 sites 60 core hours |
| `weights.py` | thermal weights of all spin states on 12 to 20 sites and on the open clusters | `clusters.csv` | 60 core hours, clusters alone at most 25 s each |
| `boundaries.py` | exact averages over periodic and antiperiodic boundaries, without paths of the hole around the torus | `boundaries.csv` | 170 core hours |
| `tables.py` | `truncated.csv` and `clusters.csv` from the raw outputs | | seconds |
| `local_weights.py` | Eq. (2) with one hole: sum over all spin states on 16 and 20 sites, Monte Carlo on 64 and 144 sites | `local_weights.csv` | 1 min on 16 threads |

Local weights from the beginning, in about two minutes on a laptop:

```sh
mkdir -p raw
for t in 0.14 -0.14; do for shape in square diamond; do
  .venv/bin/python code/src/weights.py cluster $shape $t raw/c_${shape}_$t.npz
done; done
.venv/bin/python code/src/local_weights.py raw raw/local_weights.csv
```

## Superpositions and windows of the Hubbard model (`environment/requirements-gaussianx.txt`)

| Program | Computes | Table | Cost |
|---|---|---|---|
| `half_filling.py` | superposition on 16, 36 and 64 sites without dopants, for sampled initial states | `half_filling.csv` | 1, 16 and 90 core hours |
| `twelve_sites.py` | the same on 12 sites, summed over all initial states | `half_filling.csv`, `dopants_twelve_sites.csv` | 65 core hours |
| `exact_twelve_sites.py` | exact averages on 12 sites, also without doublons | both, `no_doublons.csv` | 26 core hours |
| `collect.py` | the three tables from the raw outputs | | seconds |
| `window_weights.py` | exact weights of open windows up to 3 x 3 sites | | 1 core hour |
| `window_superposition.py` | the same from the superposition, up to 4 x 4 sites | | 1 core hour |
| `window_sampling.py` | first factor of Eq. (2) without dopants: Monte Carlo from window weights | `windows.csv` | minutes |

`bound.py` verifies the lower bound for positive mixtures of Gaussian states in one second (`supplementary/bound.md`). The sum with signs and the positive mixture were computed in the reproduction record named in `data/README.md`.
