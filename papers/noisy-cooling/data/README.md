# Data

All tables are computed by `code/src/compute.py`; no external data are used. Parameters: theta = pi/3, eta = 0.5 (random protocol), c = 1.2564 (sweep). Energies are in units of the Hamiltonian of Eq. (1), times in inverse units. `e` is the relative energy, `formula` the leading-order formula (empty for the single cycle), `protocol` one of `random`, `sweep`, `single`.

| File | Content | Used in |
|---|---|---|
| `modes.csv` | sweep, N = 400: decay per cycle 1 - p + q and e_k/g^2 of each mode for three couplings | Fig. 1(b,c) |
| `cycle_length.csv` | N = 100, no noise: energy against the length of the cycle (mean time t for the random protocol) | Fig. 2(a) |
| `total_time.csv` | length, number of cycles and total time until at most 0.1 excitations are left | Fig. 2(b), Sec. IV |
| `noise.csv` | N = 100: lowest energy for each noise rate and the length of the cycle | Fig. 2(c), Sec. IV |
| `saturation.csv` | random protocol, N = 80, t = 300: excitations over their weak-coupling value; `numerical` from the 4x4 Hamiltonian, `closed` from Eq. (11), `inverse_F` = 1/F | Fig. 3(a) |
| `occupations.csv` | occupations after a single cycle, N = 40, from the 4x4 Hamiltonian | Fig. 3(b) |
| `thermal_bath.csv` | random protocol with thermal bath, N = 100: mean of abs(n_k - f(eps_k)); `numerical` from the 4x4 Hamiltonian, `closed` from Eq. (14), `vacuum` with an empty bath | Fig. 3(c), Sec. IV |
| `thermal_noise.csv` | the same deviation minimized over t for each noise rate | Sec. IV |
| `thermal_spread.csv` | variance of n_k along one random sequence in units of f(1 - f), mean over the modes | Sec. IV |
| `gibbs_time.csv` | shortest single cycle for which the deviations add up to at most 0.1 | Sec. IV |

The minima for the single cycle are taken over a grid of parameters, so they are upper bounds. For N above 400, the 161 distinct momenta of N = 320 stand for the whole spectrum.
