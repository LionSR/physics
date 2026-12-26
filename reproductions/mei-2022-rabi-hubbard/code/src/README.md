# Programs

The programs use [gaussianx](https://github.com/LionSR/gaussianx) (`environment/requirements-gaussianx.txt`), except `read_figures.py`, which needs only NumPy and pypdf, and `compare_tables.py`, which needs only Python. Every program prints its options with `--help`. The tables that they produce are in `data/`, so the figures and checks do not need them.

| Program | Computes | Table | Cost |
|---|---|---|---|
| `chains.py` | the parameters of the ion chains, used by the programs below | | |
| `ground_states.py exact` | exact and variational ground states of two and four ions | `exact_qpt_n2_n4.csv` | 15 s |
| `ground_states.py stated` | variational ground states of ten ions, with the trap frequency of the paper | `variational_ten_ions.csv` | 2 min |
| `ground_states.py modes` | vibrations of six ions | `mode_calibration_s2.csv` | seconds |
| `ground_states.py pairs sizes ramp` | variational ground states of 2 to 16 ions for three trap frequencies | `qpt_exp_n10_pairs.csv`, `qpt_exp_sizes_bands.csv`, `adiabatic_quench_s7.csv` | not recorded |
| `phonon_cutoff.py line` | DMRG for ten ions at the measured couplings | `dmrg_ten_ions.csv` | 9 min |
| `phonon_cutoff.py cutoffs` | DMRG for ten and for 30 ions with several limits on the phonons | `phonon_cutoff.csv` | not recorded |
| `uniform_chains.py` | variational ground states of uniform chains of up to 30 ions | `qpt_uniform_scaling.csv`, `qpt_uniform_bond_check.csv` | not recorded |
| `dynamics.py exact2 harmonic ramp variational2` | evolution of two ions, and the harmonic approximation for 4 and 16 | `exact_dynamics_n2.csv`, `hp_dynamics_n4_n16.csv`, `adiabatic_quench_n2_fock.csv`, `td_ngsmps_n2.csv` | 20 s |
| `dynamics.py exact4` | exact evolution of four ions | `exact_dynamics_n4.csv` | 30 s |
| `dynamics.py larger` | the same with more phonons, for four trap frequencies | `exact_dynamics_n4_larger_basis.csv` | 3 min |
| `dynamics.py cutoffs` | four ions with at most 6, 8 and 10 phonons per ion | `exact_dynamics_n4_cutoff_s8.csv` | not recorded |
| `dynamics.py variational4 variational16` | evolution of the variational state for 4 and 16 ions | `td_ngsmps_n4.csv`, `td_ngsmps_n16.csv`, `td_ngsmps_n16_collective.csv` | not recorded |
| `read_figures.py` | measured points and published curves from the figures of the paper | `measured.csv`, `measured_ramp.csv`, `mode_spectrum.csv`, `published_ground_states.csv`, `published_dynamics.csv` | seconds |
| `compare_tables.py` | the largest difference between new tables and those in `data/` | | |

The times were measured with two threads on a laptop. The runs without a time were not repeated for this folder.

## Try it

The first two commands calculate the evolution of two ions, the harmonic approximation and the vibrations of six ions. The third one compares the four new tables with those in `data/` and prints the largest difference of each, which is below $10^{-6}$.

```sh
.venv/bin/python code/src/dynamics.py exact2 harmonic ramp --output runs/try
.venv/bin/python code/src/ground_states.py modes --output runs/try
.venv/bin/python code/src/compare_tables.py runs/try
```

## Figures of the paper

These commands download the source of the paper and read the figures again. The program checks the SHA-256 sum of every figure. It prints the error of the ticks and the difference between two readings of the same points. The option `-I` keeps Python from importing anything from the current folder.

```sh
mkdir -p runs/source runs/figures
curl -fL -o runs/source.tar.gz https://arxiv.org/e-print/2110.03227v3
tar -xzf runs/source.tar.gz -C runs/source
.venv/bin/python -I code/src/read_figures.py runs/source --output runs/figures
.venv/bin/python code/src/compare_tables.py runs/figures
```

## Full runs

Without a name after the program all its tables are calculated. The programs store finished runs in `runs/` and do not repeat them. Without `--output` they write to `data/`. The points of `phonon_cutoff.py` can be divided among processes with `--workers` or among jobs with `--shard`.

```sh
.venv/bin/python code/src/ground_states.py --output runs/tables
.venv/bin/python code/src/phonon_cutoff.py --workers 4 --output runs/tables
.venv/bin/python code/src/uniform_chains.py --output runs/tables
.venv/bin/python code/src/dynamics.py --output runs/tables
.venv/bin/python code/src/compare_tables.py runs/tables --tolerance 1e-3
```

The exact ground states need the larger tolerance, because their solver stops before it reaches its own one. The last digits of the variational states depend on the computer.

## Settings

**Chains.** The distances between the ions, the measured frequencies and the detunings of the lasers are those of the supplement of the paper. The highest measured frequency is that of the vibration in which all ions move together, which equals the trap frequency. A uniform chain has the hopping 26 kHz divided by the third power of the distance, a lowest vibration of 2 kHz, and a spin frequency equal to the frequency of the vibration of a central ion.

**Exact solution.** The ground states use the collective vibrations, with 56 and 8 levels for two ions and 24, 4, 4 and 4 for four. The evolution uses 200 steps of 2 µs. Two ions have 8 levels each at 2 kHz and 12 at 7 kHz. Four ions have 4, 8, 5 and 4 levels of the collective vibrations at 1 kHz, 5, 28, 7 and 5 at 6 kHz, and 6, 34, 9 and 6 in the larger basis. The runs with a limit for each ion last 0.5 ms.

**DMRG.** Each ion has one site for the spin and one for its phonons. The start is random, the bond dimension is 30, and the sweeps stop when the energy changes by less than $10^{-6}$ rad/ms. The limits on the phonons are 9, 10, 11, 24 and 30 for ten ions with the lowest vibration at 2 kHz, and 10 to 40 for the uniform chain of 30 ions.

**Variational state.** The minimization alternates between the spins (DMRG) and the phonons until the relative change of the energy is below $10^{-7}$. The bond dimension is 24, and 16 in the comparison with exact results. For the chains of Fig. 2 it starts with and without a displacement of the phonons and keeps the lower energy. The result is projected onto even parity. For the uniform chains there are 20 couplings and at most 200 iterations. A second solution keeps even parity from the start and is continued from one coupling to the next. Points that do not converge are solved again with up to 1000 iterations.

**Evolution of the variational state.** Every step of 2 µs updates the spins with the time-dependent variational principle for two sites and the phonons in four smaller steps. The bond dimension is 8 for two ions, 16 for four ions and for 16 ions at 1 kHz, and 24 for 16 ions at 6 kHz.

**Ramp of two ions.** The basis has 48 and 8 levels of the two vibrations. The coupling is constant during each of the 200 steps of 10 µs. In this run the coupling rises to 5.40 kHz, and the way down mirrors the way up, as the text of the paper says. The ticks of Fig. S7 show a largest coupling of 5.50 kHz and different steps on the way down, which `code/figure-reproduction/two_ions.py` follows.
