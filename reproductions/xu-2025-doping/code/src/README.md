# Programs

| Program | Computes | Table | Cost |
|---|---|---|---|
| `workbook.py` | reads the measured and published values from the source data of the journal | `measured.csv`, `warm.csv`, `published_simulations.csv`, `half_filling.csv` | seconds |
| `figure_values.py` | reads the published series expansion from four vector graphics | `diagrammatic.csv`, `structure_factor.csv` | seconds |

`workbook.py` needs openpyxl (`environment/README.md`). After downloading the four workbooks named in `data/README.md`:

```sh
.venv/bin/python code/src/workbook.py 41586_2025_9112_MOESM2_ESM.xlsx 41586_2025_9112_MOESM3_ESM.xlsx 41586_2025_9112_MOESM6_ESM.xlsx 41586_2025_9112_MOESM8_ESM.xlsx runs/tables
```

It checks the version of the workbooks and that values which appear in two panels agree.

`figure_values.py` needs `pdftocairo` from [Poppler](https://poppler.freedesktop.org). After unpacking the source of the article named in `data/README.md`:

```sh
.venv/bin/python code/src/figure_values.py d_1,0v4.pdf d_1,1v3.pdf both.pdf S_q_temperature_dependence_v5.pdf runs/tables
```

It checks the version of the files and prints how well the six clouds in the same graphics agree with `measured.csv`.

## Tensor network

The states behind `peps.csv`, `pattern.csv` and `stripe_pairs.csv` were calculated with the fermionic tensor networks of [netketx](https://github.com/LionSR/FeedforwardTNS), a library for variational Monte Carlo. This part of the library is not released yet, so these values cannot be repeated from this folder. They are preliminary and will be replaced by final ones, together with the version of the library. `peps.csv` contains every state that was sampled, including those that do not agree with the experiment.
