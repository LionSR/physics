# Data

All tables except `continuous.csv` are for the open chain with J dt = 0.2, the Neel state (spin down on even sites, up on odd sites, counted from 0) and 30 steps. `phase` is |U| dt.

| Table | Content | Used by |
|---|---|---|
| `errors.csv` | root mean square errors over 30 steps | Fig. 1(d), Table I |
| `correlations.csv` | doubly occupied sites per site and range of the covariances for 60 sites after 1, 2, 5, 10, 20 and 30 steps | Fig. 1(b, c) |
| `distances.csv` | errors of the pairs at every distance in sites, for 60 sites at phase 0.4 | `check_claims.py` |
| `timing.csv` | wall time of three repetitions with one thread on an idle server with Intel Ice Lake processors (`code/src/timing.py`) | Table I |
| `windows.csv` | windows for free fermions, and for phases whose sign alternates from step to step (`code/src/controls.py`) | `supplementary/symmetry.md` |
| `continuous.csv` | the circuit against the Hubbard model in continuous time on 10 sites (`code/src/controls.py`) | `supplementary/symmetry.md`, `supplementary/limitations.md` |
| `occupations.csv` | the calculated values of all 7260 measured quantities at phase 0.4 after every step, from the transverse contraction with the largest rank | quick claim checks in `code/figure-reproduction/README.md` |

The other tables are written by `code/src/tables.py`.

## Columns

- `errors.csv`: `method` is `moments` (size: rank), `cores` (exact windows, size: number of sites), `transverse` (size: rank) or the processor with one of the three published stages of error mitigation. `not projected` and `projected` say whether the known symmetries were imposed where this differs from the other rows of the method. `reference` names the values that the errors refer to: `exact` states (16 sites), `exact` free fermions (60 sites at phases 0 and 3.1416), or the transverse contraction with the largest rank. `occupations` runs over all modes, `pairs` over all pairs of different modes.
- `correlations.csv`: `source` is the method and its rank. `range` is the root mean square distance of two modes, weighted with their squared covariance. It is left out for the processor, where noise dominates it.
- `distances.csv`: `pairs` is the number of pairs of modes at this distance. The other columns are root mean square errors over these pairs and 30 steps for the moments with rank 96, windows of 14 sites, and the processor with full error mitigation. The reference is the transverse contraction with the largest rank.
- `windows.csv`: errors of windows of `width` sites on 60 sites against `reference`, and doubly occupied sites per site after the last step.
- `continuous.csv`: root mean square differences over 30 steps between the circuit with `U_circuit` and J dt = `step` and the Hubbard model with `U_continuous`, for a Neel state or one with a vacancy.
- `occupations.csv`: `p` and `q` are modes, for example `12u` for spin up on site 12. The value is <n_p n_q>, and <n_p> for p = q.

## Origin of the measured values

The processor values were published by the authors of [arXiv:2605.04025](https://arxiv.org/abs/2605.04025) in [issue 231](https://github.com/quantum-advantage-tracker/quantum-advantage-tracker.github.io/issues/231) of the Quantum Advantage Tracker (file `Archive.zip`, SHA-256 `9d7734e0387d2b1d987cc8dcc2836b1c5cd2dda869c0d8f1cf1ecb8e7124ea61`). The archive states no licence, so it is not included, and the tables contain only errors and averages derived from it. Nothing in the figure, the table or the claim checks needs it. Only `code/src/processor.py` and `code/src/tables.py write` read it:

```sh
curl -L -o Archive.zip https://github.com/user-attachments/files/30198836/Archive.zip   # 5.5 MB
.venv/bin/python code/src/processor.py Archive.zip                                     # checks the SHA-256 and lists the content
```
