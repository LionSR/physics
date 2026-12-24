---
name: local-weights
description: Calculate the spin correlations around one mobile hole in the t-t' Hubbard model at strong interaction from local weights, Eq. (2) of this paper. Use it when a reader wants these correlations for another diagonal hopping, interaction or temperature than those in the tables, or wants to repeat the main result.
---

# Local weights around one hole

The weight of a snapshot is a product of exact weights of small windows with the hole at rest, times one factor for the motion of the hole in a cluster of 13 sites. This skill computes both and samples the spins on 64 or 144 sites. It is a tool and not a claim of the paper.

## Steps

1. Set up the environment (`environment/README.md`, only `requirements.txt` is needed).
2. Compute the weights of the cluster for the diagonal hopping t', here 0.14t. This takes about a minute.

   ```sh
   mkdir -p raw
   .venv/bin/python code/src/weights.py cluster diamond 0.14 raw/c_diamond_0.14.npz
   ```

3. Run this program from the folder of the paper. It takes about a minute on eight cores.

   ```python
   import sys
   from concurrent.futures import ThreadPoolExecutor

   sys.path.insert(0, "code/src")
   from hole import BETAS, NAMES, Torus
   from local_weights import local_terms, monte_carlo

   tprime, torus = 0.14, Torus(64)
   terms = local_terms(torus, tprime, "diamond", "raw")
   with ThreadPoolExecutor(8) as pool:
       for k, beta in enumerate(BETAS):
           value, error = monte_carlo(torus, terms, k, pool, chains=16, sweeps=4000)
           print(f"T = {1 / beta:.2f}t:", ", ".join(f"{name} {v:.3f}({1e3 * e:.0f})" for name, v, e in zip(NAMES, value, error)))
   ```

   The numbers must agree with the rows for 64 sites and the cluster `diamond` in `data/local_weights.csv` within the errors in parentheses, which count the last digit. The names of the correlations are explained in `data/README.md`.
4. For another diagonal hopping, change `0.14` in both steps. With 0.3 the pair across the hole is weaker: -0.020(2), -0.013(3) and -0.001(2) at the three temperatures.
5. For other temperatures or another interaction, change `BETAS` (inverse temperatures in units of 1/t) or `U` in `code/src/hole.py`, and repeat step 2, because the weights of the cluster depend on both.

## How far to trust the result

- Exact values exist for t' = 0.14t and -0.14t, U = 11.2t and temperatures from t/2 to t/4 on up to 20 sites (Table I). For other values the error of Eq. (2) is not known. It grows as the temperature falls, because the hole then moves farther than the cluster reaches.
- The model is of second order in the hopping. At U = 11.2t it is far from the Hubbard model next to the hole (Table I, last row). It becomes better as U grows (`supplementary/limitations.md`).
- The formula is for one hole. With several holes it was not tested.
- The result is for one spin component. Statistical errors in parentheses do not contain the error of the formula.
