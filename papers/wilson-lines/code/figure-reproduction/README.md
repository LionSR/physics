# Figures, tables and claim checks

Every figure and table of the paper has one script. All of them read only the small tables in `data/`, take a few seconds, and write to `code/figure-reproduction/generated/` (ignored by git). Run them from the folder of this paper after the setup in [`environment/README.md`](../../environment/README.md).

## Figures and tables

| Item | Paper file | Script | Inputs in `data/` | Generated output | Status | Notes |
|---|---|---|---|---|---|---|
| Fig. 1, the line counts bonds | `paper/fig1.pdf` | `fig01_bond_count.py` | `bond_count.csv`, `published_lines.csv`, `random_lines.csv` | `fig1.pdf`, `fig1.png` | reproduced | (a) is a drawing without data |
| Fig. 2, exact lines at U = 0 | `paper/fig2.pdf` | `fig02_exact_lines.py` | `exact_lines.csv`, `published_lines.csv`, `random_lines.csv`, `measured_lines.csv` | `fig2.pdf`, `fig2.png` | reproduced |  |
| Fig. 3, exact open 5 x 4 lattice | `paper/fig3.pdf` | `fig03_open_lattice.py` | `open_lattice_lines.csv`, `open_lattice_random.csv` | `fig3.pdf`, `fig3.png` | reproduced | also writes `fig3.txt`, see below |
| Fig. 4, line and string contrast | `paper/fig4.pdf` | `fig04_string_contrast.py` | `neel_lines.csv`, `string_contrast.csv` | `fig4.pdf`, `fig4.png` | reproduced |  |
| Fig. 5, trapped-ion experiment and exact clusters | `paper/fig5.pdf` | `fig05_trapped_ions.py` | `trapped_ion_lines.csv`, `trapped_ion_shuffled.csv`, `trapped_ion_loops.csv`, `cluster_lines.csv`, `cluster_random.csv` | `fig5.pdf`, `fig5.png` | reproduced |  |
| Table 1, errors of the late-time lines | in `paper/main.tex` | `table01_errors.py` | `published_lines.csv`, `exact_lines.csv`, `random_lines.csv`, `measured_lines.csv` | `table01.txt` | reproduced | late-time values of Supplementary Tables 1 and 2 |
| Table 2, share of the exact line | in `paper/main.tex` | `table02_local_share.py` | `open_lattice_lines.csv`, `open_lattice_random.csv`, `arrangements.csv`, `cluster_lines.csv`, `cluster_random.csv` | `table02.txt` | reproduced | selected from Supplementary Tables 4 to 6 |
| Supplementary Table 1, deviation from the random model | in `paper/supplement.tex` | `tableS1_random_model.py` | `random_lines.csv`, `published_lines.csv`, `exact_lines.csv` | `tableS1.txt` | reproduced |  |
| Supplementary Table 2, errors against the exact line | in `paper/supplement.tex` | `tableS2_exact_errors.py` | `published_lines.csv`, `exact_lines.csv`, `random_lines.csv`, `measured_lines.csv` | `tableS2.txt` | reproduced |  |
| Supplementary Table 3, sums over the distances | in `paper/supplement.tex` | `tableS3_line_sums.py` | the same as Supplementary Table 2 | `tableS3.txt` | reproduced |  |
| Supplementary Table 4, random over exact line on open lattices | in `paper/supplement.tex` | `tableS4_open_lattices.py` | `open_lattice_lines.csv`, `open_lattice_random.csv`, `arrangements.csv` | `tableS4.txt` | reproduced |  |
| Supplementary Table 5, trapped-ion state on clusters | in `paper/supplement.tex` | `tableS5_clusters.py` | `cluster_lines.csv`, `cluster_random.csv` | `tableS5.txt` | reproduced |  |
| Supplementary Table 6, other spin pairs and charges on 4 x 3 sites | in `paper/supplement.tex` | `tableS6_pairs_and_charges.py` | `arrangements.csv` | `tableS6.txt` | reproduced |  |

The five figures are byte-identical to those in `paper/`, and the tables agree with the paper in all printed digits, which `check_claims.py` tests.

`fig3.txt` lists the numbers of Fig. 3, averaged over pairs. Its differences have a sign, while the lower panels show those of the magnitudes. The last column is the number of pairs in the exact state divided by that in the random configurations.

```sh
.venv/bin/python code/figure-reproduction/fig01_bond_count.py
.venv/bin/python code/figure-reproduction/fig02_exact_lines.py
.venv/bin/python code/figure-reproduction/fig03_open_lattice.py
.venv/bin/python code/figure-reproduction/fig04_string_contrast.py
.venv/bin/python code/figure-reproduction/fig05_trapped_ions.py
.venv/bin/python code/figure-reproduction/table01_errors.py
.venv/bin/python code/figure-reproduction/table02_local_share.py
.venv/bin/python code/figure-reproduction/tableS1_random_model.py
.venv/bin/python code/figure-reproduction/tableS2_exact_errors.py
.venv/bin/python code/figure-reproduction/tableS3_line_sums.py
.venv/bin/python code/figure-reproduction/tableS4_open_lattices.py
.venv/bin/python code/figure-reproduction/tableS5_clusters.py
.venv/bin/python code/figure-reproduction/tableS6_pairs_and_charges.py
```

## All numbers in the text

```sh
.venv/bin/python code/figure-reproduction/check_claims.py
```

reads the printed numbers from `paper/main.tex` and `paper/supplement.tex`, recomputes them from `data/`, and prints the paper value, the computed value and pass or FAIL for each of them. A number passes if the computed value, and its error if one is printed, rounds to the printed one. Claims in words are tested against limits that are printed. The script ends with a list of the numbers it cannot recompute. Expected result: 864 of 864 comparisons pass, in about half a minute.

```sh
make -C code/cpp
.venv/bin/python code/figure-reproduction/check_small_systems.py
```

tests the programs behind the data on systems that can be solved by exact diagonalization or enumeration. Expected result: 22 of 22 checks pass, in about one minute.

## Quick claim checks

| Claim | Paper | Data | Command | Expected | Evidence |
|---|---|---|---|---|---|
| Random bitstrings reproduce the published 6x6 lines at late times and U = 0, 4 to 4 to 9% | abstract, Table 1, Supplementary Table 1 | `random_lines.csv`, `published_lines.csv` | `tableS1_random_model.py`, and `code/regenerate/random_lines.py` for new random bitstrings at t = 0.9 (one minute with four processes, needs `make -C code/cpp`) | rows "published, 6x6": 0.08, 0.09 without and 0.04, 0.07 with flux; the new lines agree with the shipped ones within 0.004, and at t = 0.9 they are 8% without and 4 to 5% with flux away from the published ones | published curves against our simulation |
| The published late-time curves on 6x6 deviate from the exact ones by 53% and 29%, the tensor network by 26% and 16% | Table 1, Supplementary Table 2 | `exact_lines.csv`, `published_lines.csv` | `tableS2_exact_errors.py` | rows "6x6": 0.53, 0.26 without and 0.29, 0.16 with flux | published curves against exact sampling |
| The tensor network is closer to the exact line in 67 of 80 cases | Supplementary Note 3 | the same | `check_claims.py` | 67 of 80; 70 if both are compared with continuous time | aggregate over 20 times, 2 fluxes, 2 sizes |
| The reweighted 6x6 shots differ from the random model by at most 1.7 standard errors | Supplementary Note 2 | `excess.csv` | `grep "^6,.*late" data/excess.csv` | `mean_excess` and `error` 0.0511(309), 0.0268(174), -0.0049(425), -0.0339(290) at U = 0 and 4 | raw shots, reweighted |
| On 5x5 sites the shots do contribute at U = 0 | Supplementary Note 2 | `excess.csv` | `grep "^5,.*,0,late" data/excess.csv` | 0.2119(175) without, 0.0284(85) with flux | raw shots, reweighted |
| Opposite-spin constraints remove most of the error at U = 0 | Table 1, Supplementary Note 3 | `measured_lines.csv`, `exact_lines.csv` | `tableS2_exact_errors.py` | last column 0.09 and 0.08 on 6x6 at late times | raw shots, reweighted |
| The flux no longer enhances the exact line from t = 1.1 on | Supplementary Note 3 | `exact_runs.csv` | `check_claims.py` | on 6x6 sites, flux over no flux between 0.75 and 0.87 for 1.1 <= t <= 1.2 | exact sampling |
| On an exact open 5 x 4 lattice at U = 4 random configurations with the same local averages give 102% of the line without and 97% with flux, summed over distances 3 to 7 | Table 2, Supplementary Note 4 | `open_lattice_lines.csv`, `open_lattice_random.csv` | `tableS4_open_lattices.py` | row "5x4, U = 4": 101.7 and 97.2 per sample, 98.3 and 94.9 per pair. `fig03_open_lattice.py` prints the single distances per pair: `exact` and `random` agree within 5% without flux, and with flux within 15% at distance 3 and 7% beyond | exact state vectors against Monte Carlo sampling |
| At U = 4 the exact lines grow with distance like the number of bonds or more slowly in the late-time window of each experiment | Results, Supplementary Notes 4 and 6 | `open_lattice_lines.csv`, `cluster_lines.csv` | `fig03_open_lattice.py`, `tableS5_clusters.py` | `fig03_open_lattice.py`, column `exact`: -0.0241 to -0.1087 without and -0.0259 to -0.1070 with flux, factors 4.5 and 4.1 for five times as many bonds; `tableS5_clusters.py`, samples with a pair: a factor of 2.0 for twice as many bonds | exact state vectors |
| The same holds for other initial states | abstract, Supplementary Note 4, Supplementary Table 4 | `open_lattice_lines.csv`, `open_lattice_random.csv`, `arrangements.csv` | `tableS4_open_lattices.py` | rows with U = 4: 96 to 102% on 5 x 4 sites for three states; 101(3) and 96(3)% over all 123 arrangements on 4 x 3 sites | exact state vectors against Monte Carlo sampling, and full enumeration |
| At U = 8 the random configurations give 11 to 12% too much, half to two thirds of it from more pairs | Table 2, Supplementary Note 4 | `open_lattice_lines.csv`, `open_lattice_random.csv` | `tableS4_open_lattices.py`, `check_claims.py` | row "5x4, U = 8": 112.0 and 110.7 per sample; share of the pairs in the excess 0.52 without and 0.66 with flux | exact state vectors against Monte Carlo sampling |
| On this lattice at U = 4 the flux enhances the line only up to t = 0.9 | Supplementary Note 4 | `open_lattice_lines.csv` | `check_claims.py` | flux over no flux 1.11, 1.27, 1.25, 1.07, 0.90, 0.82, 0.80 for t = 0.6 to 1.2 | exact state vectors |
| The raw shots retain 48(1)%, 20(2)%, 6(2)% of the string contrast | Results, Fig. 4c | `string_contrast.csv` | `fig04_string_contrast.py`, `check_claims.py` | percentages in Fig. 4c | raw shots against Wick's theorem |
| Random bitstrings do not reproduce the string contrast | Results, Fig. 4b | `string_contrast.csv` | `grep "^4,0,0.3-0.5,2" data/string_contrast.csv` | exact -0.066, mitigated -0.034, random -0.001 | simulation and raw shots |
| Shuffled trapped-ion strings give the same lines within the errors at U = 4, 1 <= t <= 2 | abstract, Supplementary Note 6 | `trapped_ion_shuffled.csv` | `grep "^4,device,all,1,2" data/trapped_ion_shuffled.csv` | `value` -0.0080, -0.0125, -0.0164; `shuffled` -0.0057, -0.0112, -0.0138; `chi2` 3.3. The paper quotes the released averages -0.0080, -0.0124 and -0.0163, which are rounded for every single time | raw shots against the same shots with shuffled sites |
| and nearly the same decay of closed loops | Supplementary Note 7 | `trapped_ion_loops.csv` | `grep "^4,device,all,1,2,1760,[0-9]*,10," data/trapped_ion_loops.csv` | `value` 0.0347 to 0.0022, `shuffled` 0.0382 to 0.0028 | raw shots against an exact average over all orders of the sites |
| On exact clusters with the trapped-ion state at U = 4 random configurations with the same local averages give 79 to 86% of the line and 91 to 95% of its growth | Table 2, Supplementary Table 5 | `cluster_lines.csv`, `cluster_random.csv` | `tableS5_clusters.py` | rows "all samples": random over exact line 79 to 83% at distance 3 and 85 to 86% at distance 4; share of the growth 91 to 95%, and 87 to 89% in the rows "samples with a pair" | exact state vectors against Monte Carlo sampling |
| At earlier times, 0.6 <= t <= 1.2, the part of the trapped-ion line beyond local averages grows faster than the number of bonds, and only with the interaction | Supplementary Note 6 | `cluster_lines.csv`, `cluster_random.csv` | `check_claims.py` | samples with a pair, distance 4 over distance 3: 2.4 to 2.8 at U = 4 and 0.5 to 1.0 at U = 0 | exact state vectors against Monte Carlo sampling |
| The mitigated trapped-ion data have 14% more doublons at U = 4 than Majorana propagation of the same circuit | Supplementary Note 6 | `trapped_ion_doublons.csv`, `local_values_clusters.csv` | `check_claims.py` | averages over 1 <= t <= 2 on 28 sites: 4.44(9) against 3.91; in continuous time 4.2 to 4.3 on the exact clusters and 3.4 for the tensor network | released values against each other, and exact state vectors |
| The Trotter steps of the trapped-ion experiment lower the number of doublons at U = 4 and cause its increase at late times | Supplementary Note 6 | `trotter_doublons.csv`, `trapped_ion_doublons.csv`, `local_values_clusters.csv` | `check_claims.py` | circuit over continuous time 0.91 on the 5 x 4 cluster and 0.92 and 0.91 on two tori; growth from t = 1.6 to 2.0 by 10% and 12 to 14% in the circuit against less than 1% and 2 to 4% in continuous time | exact states without sampling |
| On an open lattice of 12 sites at U = 4, 1.0 <= t <= 1.2 and distances 3 and 4 local averages fix the mean line for initial singlets, but not for initial triplets | Table 2, Supplementary Table 6 | `arrangements.csv` | `tableS6_pairs_and_charges.py` | rows "U = 4": ratio 98.8 to 100.0 for singlets, 91.9 to 94.0 without and 80.1 with flux for triplets | full enumeration, no sampling |
| On small tori with the boundary of the trapped-ion experiment and a holon and a doublon at the start, local averages give the line for singlets, but too small a line for triplets | Supplementary Note 6 | `small_tori.csv` | `check_claims.py` | U = 4, 1 <= t <= 2: 100.0 to 104.4% for singlets, 83.8 to 94.6% for triplets | full enumeration, no sampling |
| At U = 0 the exact closed loops with perimeter 16 grow by 19% from area 7 to 13, the mitigated ones by a factor of 2.0 | Supplementary Note 7 | `trapped_ion_loops.csv` | `grep "^0,.*,all,1,2,[0-9]*,16," data/trapped_ion_loops.csv` | areas 7 and 13 of the rows `exact_circuit`: `value` 0.0073 and 0.0087; of the rows `device`: `mitigated` 0.0056 and 0.0113 | exact sampling against published values |

No blockers: all rows run from the shipped tables. Commands without a folder are in `code/figure-reproduction/` and run with `.venv/bin/python`.

## Regenerating the tables in `data/`

The scripts are in [`code/regenerate/`](../regenerate/). Without options each one recomputes a few entries and compares them with the shipped table. With `--all` it recomputes everything, except the state vectors on 20 sites. Many scripts start from the seeds of the shipped tables. A largest difference of 0 then shows that the code gives the same table again. It is no statistical test.

The status describes a full run with the code of this package:

- `reproduced`: it was done and gave the shipped table within the tolerance that the script prints. For the state vectors every run was a job of its own, with the functions of the script.
- `runs-but-differs`: it was done, and the shipped table comes from another implementation. The note gives the difference.

| Tables | Script | Status of a full run | Notes |
|---|---|---|---|
| `published_lines.csv` | `published_lines.py` | reproduced | all 6,048 entries; needs the arXiv source and Poppler |
| `local_values_*.csv` | `local_values.py` | reproduced | needs the raw data |
| `random_lines.csv`, `random_fits.csv` | `random_lines.py` | reproduced | about seven core hours; the default run repeats seven models, among them the four behind the 4 to 9% at t = 0.9. Series `paper_second_run` comes from a second implementation and has no script here |
| `exact_lines.csv`, `exact_runs.csv` | `exact_lines.py` | reproduced | about 35 core hours; all 1,120 values agree to six decimals. The default run repeats one complete 5 x 5 run and the first chains of one 6 x 6 run |
| `measured_lines.csv`, `line_sums.csv`, `bond_count.csv`, `first_times.csv` | `measured_lines.py` | reproduced | needs the raw data |
| `excess.csv` | `measured_lines.py --all` | runs-but-differs | the shipped table is from a second implementation; the two agree within 0.1 standard errors at late and 0.3 at early times |
| `raw_excess.csv` | `raw_excess.py` | reproduced | needs the raw data |
| `string_contrast.csv`, `neel_lines.csv`, `bonds_on_path.csv` | `string_contrast.py` | reproduced | needs the raw data, although only the series `raw`, `mitigated` and `random_all_pairs` use them |
| `trapped_ion_lines.csv`, `trapped_ion_shuffled.csv`, `trapped_ion_loops.csv` | `trapped_ion.py` | reproduced | needs the raw data; the exact samples were drawn time by time with the settings of the script |
| `trapped_ion_doublons.csv` | `trapped_ion_doublons.py` | reproduced | needs the raw data |
| `local_values_clusters.csv`, `cluster_lines.csv`, `cluster_loops.csv` | `clusters.py` | reproduced | U = 4 needs `--state-vectors` and about 300 GB of memory. The shipped values at U = 4 are from the samples of an earlier run. In a full second run with the same seeds no line differs from them by more than 2.6 combined standard errors |
| `cluster_random.csv` | `clusters.py` | reproduced | needs only the shipped local values |
| `local_values_open_lattice.csv`, `open_lattice_lines.csv` | `open_lattice.py` | reproduced | U = 4 and 8 need `--state-vectors` and about 230 GB of memory. The shipped values at U = 4 and 8 are from the samples of an earlier run. In a full second run with the same seeds no line differs from them by more than 2.2 combined standard errors |
| `open_lattice_random.csv` | `open_lattice.py` | reproduced | needs only the shipped local values |
| `arrangements.csv` | `arrangements.py` | reproduced | no sampling, all entries agree to 2e-6 |
| `small_tori.csv` | `small_tori.py` | reproduced | no sampling, all entries agree to 2e-6 |
| `trotter_doublons.csv` | `trotter_doublons.py` | reproduced | no sampling. On 12 sites all entries agree to 2e-6. The rows of the 5 x 4 cluster need `--state-vectors` and about 300 GB of memory. In continuous time they are extrapolated from the time steps 0.1 and 0.05 |
