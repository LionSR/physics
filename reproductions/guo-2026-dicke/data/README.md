# Data

Couplings, fields and detunings are frequencies in kHz, that is, divided by $2\pi$. Times are in ms. The column `initial` is `x` for spins that start along $-x$ and `y` for $-y$ (first measurement of the 60 ions), and `plus_x` and `plus_y` for $+x$ and $+y$ (second measurement). The paper calls the two states of the crystal of 200 ions $+x$ and $+y$, but in our tables they are $-x$ and $-y$ (`supplementary/panels.md`). Figure names are those of arXiv:2603.27627v3.

| Table | Content | Made by |
|---|---|---|
| `reference.csv` | measured mean spin with errors, measured total spin, and published curves for one, two and three groups | `read_source_data.py`, from the released files |
| `second60.csv` | second measurement of the 60 ions: mean spin with errors, and total spin | `read_source_data.py --second`, from the released files |
| `detunings.csv` | released curves for three groups at detunings of 0.4, 0.5 and 0.6 kHz | `read_source_data.py`, from the released files |
| `crystal200.csv` | measured mean spin and total spin of the crystal of 200 ions, with errors | `read_source_data.py --shots`, from the released single shots |
| `calibration60.csv` | couplings of the 60 ions and phases of their groups | `digitize_couplings.py`, from Fig. 7 of the paper |
| `map200.csv` | light shift, vibration and phase for a crystal of 200 ions | `digitize_couplings.py --fig6`, from Fig. 6 of the paper |
| `echo.csv` | one, two and three groups with the printed inputs, approximate treatment of the vibration | `grouped_echo.py` |
| `checks.csv` | the same with other numerical settings, and with a field of 85 Hz | `grouped_echo.py --action checks` |
| `explicit.csv` | exact calculation for one, two and three groups, four sets of inputs and all four initial states | `explicit_oscillator.py` |
| `published_inputs.csv` | inputs of the published curves | `explicit_oscillator.py --fit` for one and two groups, names of the released files for three |
| `rounding.csv` | changes of the exact calculation for two groups if a printed input changes by half of its last digit | `explicit_oscillator.py --rounding 2` |
| `fock.csv` | independent exact calculation for two groups at 4 ms | `explicit_endpoint.py` |
| tables in `individual/` except `scores.csv` | individual couplings for 60 and 200 ions | `individual_echo.py` |
| `early.csv` | field and strength of the couplings that follow from the first 0.75 ms | `truncated_wigner.py early` |
| `fits.csv` | inputs of the model with individual couplings, fitted to all times of a measurement | `truncated_wigner.py fit` |
| `fitted_curves.csv` | the evolution for these inputs | `truncated_wigner.py curves` |
| `scores.csv`, `individual/scores.csv` | deviations from the experiment and from the published curves | `compare.py` |
| `guo-fig8.csv`, `guo-fig1g.csv` | one row for every measured value and model | `compare.py` |

`compare.py` is in `code/figure-reproduction/`, the other programs are in `code/src/`.

## Columns that need explanation

- All tables. `x`, `y` and `z` are the mean spin components, and `s2` is the total spin divided by its largest value. In the calculated tables `photons` is the mean number of vibrational quanta, and `run` a code that identifies the run by its inputs.
- `reference.csv`. `clusters` is the number of groups in the published curve (`theory_x`, `theory_y`, `theory_z`). The measured values are the same for all three. `se_x`, `se_y` and `se_z` are the published standard errors from 200 repetitions. `s2` is $60/62$ times the sum of the three released second moments, for which the files have no errors.
- `second60.csv`. The columns are those of `reference.csv`. The second moments have no errors in the files either.
- `echo.csv`, `checks.csv`, `scores.csv`. `clusters` is the number of groups. `mean_x`, `mean_y` and `mean_z` average over all times up to the present one, as in Figs. 1(e, f). `steps` counts the time steps in 0.125 ms, and `bond` is the bond dimension between the groups. `max_dx` to `max_ds2` are the largest changes against `echo.csv`. `rms_theory` is the root mean square distance from the published curves, `rms_exp` the one from the measured mean spin, and `rms_s2` the one from the measured total spin. `chi2_ngs` is the $\chi^2$ of our calculation and `chi2_source` the one of the published curves.
- `explicit.csv`. `inputs` is `printed` (values printed in the paper), `field` (the same with 85 Hz), `phases` (printed values with the opposite sign of the phases) or `curves` (inputs of the published curves). `x_1` to `z_3` are the components of the mean spin of each group, from the strongest to the weakest coupling. The table has ten digits.
- `published_inputs.csv`. `phase_1_pi` to `phase_3_pi` are the phases of the groups in units of $\pi$ for the Hamiltonian of the report. Only their differences matter. `origin` is `fit` or `file names`. The files contain the phases with the opposite sign (`supplementary/checks.md`).
- `rounding.csv`. `input` is the changed input and `value` its new value. The last two columns are the largest changes over all times, for the three components of the mean spin and for the total spin.
- `early.csv`. `reversed` names the measured components whose sign is reversed before the fit, and `none` stands for the signs of the released files. `axes` is `xy` for a joint fit to both initial states, or `x` or `y` for one of them. `field_khz` and `coupling_factor` are fitted, with their statistical errors, for the given detuning. `chi2` is the sum of the squared deviations in units of the error bars, for 24 or 12 values. The fits have no phases, and they allow fields from 50 to 200 Hz and factors from 0.3 to 2. With one or two reversed components they end at one of these limits.
- `fits.csv`. `phases` is the factor of the printed mean phases of three groups: 1, 0 (no phases) or $-1$ (opposite sign). `fit` is `printed` (nothing fitted), `constants` (field, factor of all couplings, detuning), `fluctuations` (the same and their changes from one repetition to the next), `spread` (the constants and the differences between the couplings) or `both`. `fitted_inputs` counts the fitted inputs. `spread_factor` multiplies the differences of the couplings from their mean. `field_width` and `coupling_width` are the standard deviations of the field and of the strength of the couplings relative to their means, and `detuning_width_khz` is the one of the detuning.
- `fitted_curves.csv`. `x_1` to `z_2` are the components of the mean spin of the strongly coupled half (1) and of the weakly coupled half (2).
- `fock.csv`. `levels` is the number of levels of the vibration, and `seconds` the run time.
- `crystal200.csv`. `x`, `y` and `z` are averages of $2n-1$ over all ions and repetitions, where $n$ is the released outcome 0 or 1. This is the rule of the authors' programs for Figs. 1 and 2 (`supplementary/panels.md`). `s2` is the sum of the second moments of the three spin components, divided by its largest value $100\cdot101$. `se_x` to `se_s2` are standard errors from the scatter of 200 repetitions.
- `individual/`. The names contain the pattern, the initial state, the bond dimension (`b`), the time steps in half of the spacing (`s`), the Krylov vectors (`k`), the number of times (`n`) and their spacing in ms (`dt`). In `individual/scores.csv`, `final_s2` is the total spin at 4 ms. The pattern, which is also a column of `individual/scores.csv`, is one of these:
  - `zero`, `group3`, `curves`: individual couplings of 60 ions without phases, with the printed mean phases of three groups, or with the opposite sign of these phases and a field of 85 Hz.
  - `two`, `three`: the printed couplings and phases of two and three groups, but one site for every ion. They test the method.
  - `map200`, `map200_opposite`: 200 ions with a laser 0.5 kHz below the vibration, with the phases as drawn in the paper or with the opposite sign. The runs from `plus_y` start along the direction that the paper names.
- `guo-fig8.csv`, `guo-fig1g.csv`. `theory` is `m1`, `m2` and `m3` for one, two and three groups, and `group3` and `zero` for individual couplings. `value`, `err_lo` and `err_hi` are measured, `prediction` is calculated. `finding` says whether the prediction lies `within` the error bar or `outside`. It is `inconclusive` for individual couplings, because their phases are assumed, and for the total spin, because it has no released error bar. `mc_se` is empty, because the calculations have no statistical error. `task` is the same in all rows.
- `calibration60.csv`. `ion` counts from left to right in the image, and `x_px`, `y_px` are pixels of the image. `window_sensitivity_khz` is the largest change of a reading with other sizes of the sampled window. `phase_rad` is empty, because the paper has no phases of single ions. `group2` and `group3` number the groups from the strongest to the weakest coupling, as read from the colors of the markers in Figs. 7(b, c). `phase_group2_pi` and `phase_group3_pi` are the printed mean phases of these groups in units of $\pi$.
- `map200.csv`. The four values are read from Figs. 6(a) to 6(d): light shift in kHz, vector of the center-of-mass vibration, vector of the third highest vibration, and phase in radians.

## Origin of the measured and published values

`reference.csv`, `second60.csv`, `detunings.csv` and `crystal200.csv` come from the files that the authors released, [Figshare, version 6](https://doi.org/10.6084/m9.figshare.31307455.v6) of 5 December 2026 (`source_data_1206.rar`, MD5 `99c98af1072163108bc62151529cdab1`). The values are not rounded. In `crystal200.csv` we averaged the single shots ourselves. The release does not name a licence. The authors calculated their curves from $+x$ and reverse the sign of the $x$ component in their plots. `read_source_data.py` does the same. It also checks that every standard error follows from the mean and the second moment of the same axis. This test would fail if the columns of two axes were interchanged in one of the three. The files of the second measurement are in the folder for Fig. 2 of the release, and one of them has another initial state in its name than in its values (`supplementary/panels.md`).

The couplings of the single ions and the maps for 200 ions are not in the release. We read them from the images in the PDF of version 3 (SHA-256 `00e549b7680d41fda81c8e99204d4690b12ed30d079e9a66f98c1c3188a6f91e`). The figures of the paper are under the [arXiv non-exclusive licence](https://arxiv.org/licenses/nonexclusive-distrib/1.0/license.html). Our figures redraw the values in our own layout. The error of a reading is discussed in `supplementary/checks.md`.
