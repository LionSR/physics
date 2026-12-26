# Data

All quantities are in units of the lattice spacing, as in arXiv:2612.15713v1.

| Table | Content | Made by |
|---|---|---|
| `measured.csv` | measured points of Figs. 2b, 2d and 4 of the paper, with error bars | `code/src/figures.py` |
| `published_exact.csv` | vertices of the exact curves in the same panels | `code/src/figures.py` |
| `sweeps.csv` | ground state against the mass at the two couplings of these figures | `code/src/run.py` |
| `transitions.csv` | mass of the transition against the coupling | `code/src/run.py` |
| `z2.csv` | both sides of the level crossing in SU(2) and in the adjusted Z$_2$ model | `code/src/run.py` |

- `twice_largest_spin` is twice the largest $j$ of a link: 1 is the model of the experiment, and 12 stands for the full group.
- `coupling` is the rounded value of the paper, and `g` the one of the calculation.
- `stage` is the step of the error mitigation: `raw`, `REM` (readout corrected) or `REM+ODR+PS` (all steps).
- `density` is $\rho$, `mesons` and `baryons` are $p_{\mathrm{mes}}$ and $p_{\mathrm{bar}}$ of Eq. (5) of the paper, `magnetic` is $\langle H_B\rangle$, and `plaquette` is $\langle\mathrm{tr}\thinspace U\rangle/2$.
- `sector` is `odd` for the sector of the broken string and `even` for that of the symmetric intact string.
- `electric_factor`, `hopping_factor` and `magnetic_factor` are the three adjusted factors of the Z$_2$ model.
- `breaking_mass` is the mass with $\rho=1/2$, and `crossing_mass` the mass where the lowest levels of both sectors cross. It is empty if they do not cross above $m=0$. The columns that end in `_odd` and `_even` describe the two states at the crossing.

The figures are `mesons_baryons_magnetic_paper.pdf` and `energy_stack_paper.pdf` in the [source of arXiv:2612.15713v1](https://arxiv.org/e-print/2612.15713v1). Their SHA-256 checksums are in `code/src/figures.py`. The files are not part of this folder.
