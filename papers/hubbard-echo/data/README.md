# Data

Magnetizations are per site. `flux_pi` is 0 or 1. The initial state is the Néel state with one vacancy.

| File | Content | Used in |
|---|---|---|
| `echo_4x4.csv` | exact 4x4, pi flux: magnetization, doubly occupied sites per site, and charge on the vacancy site, after each step at hopping 0.4 per step | Fig. 2(a,b) |
| `infinite_u_3x3.csv` | exact 3x3, no flux: magnetization, doubly occupied sites per site, and hole density on the vacancy site, for infinite U, U=0 (48 steps) and circuits at phase pi | Fig. 2(c) |
| `magnetization.csv` | U/J=8, three symmetric steps: `exact` (4x4), `fold_K0` to `fold_K6` (at most K interacting sites), `published_mitigated` and `published_continuous_time` | Fig. 2(d) uses 6x6 with pi flux |

The two `published_` columns derive from Zenodo record [17881822](https://zenodo.org/records/17881822), version 1.0.1, CC BY 4.0, by Phasecraft: the error-mitigated values and the continuous-time tensor-network values at bond dimension 2048.
