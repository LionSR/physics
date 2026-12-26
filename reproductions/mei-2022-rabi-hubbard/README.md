# Trapped ions in the Rabi-Hubbard model: four calculations and one experiment

Sirui Lu. Draft 0.1.0, December 2026. [Report](paper/report.md)

A comparison with the experiment of Q.-X. Mei et al., *Experimental Realization of the Rabi-Hubbard Model with Trapped Ions*, [Phys. Rev. Lett. **128**, 160504 (2022)](https://doi.org/10.1103/PhysRevLett.128.160504), [arXiv:2110.03227v3](https://arxiv.org/abs/2110.03227v3). Lasers couple the spins of up to 16 trapped ions to the vibrations of the ion chain. The authors increase the coupling slowly to cross a phase transition, and they switch it on suddenly to watch the spins evolve. In the table, $g_c$ is the critical coupling of mean-field theory.

| Theory | What it assumes | How it compares |
|---|---|---|
| Exact solution | The model for two and four ions, with a limited number of phonons (quanta of vibration) | The correlation of two ions starts to rise at a smaller coupling than calculated. Above $1.1\thinspace g_c$ it reaches at least 90% of the calculated value. After the sudden start at strong coupling two ions follow the calculation with a smaller amplitude. For four ions the fast decay agrees, and after 0.13 ms drifts of the trap prevent the test. |
| DMRG | The ground state of ten ions, with at most 24 phonons per ion | The correlations rise near the predicted coupling, but more slowly. At the two largest couplings the central ions are less correlated than calculated, and the two most distant pairs more. |
| Variational state | Phonons that are displaced depending on the spins, without a limit on their number | Agrees with DMRG except close to the transition. Above $1.1\thinspace g_c$ the central ions of chains with six to 16 ions have 35 to 81% of its correlation. It comes close to the evolution of 16 ions, but its accuracy there is unknown. |
| Harmonic approximation | Oscillators in place of the spins | Shows why the spins turn only at strong coupling. It fails soon after they start to turn. |
| Published with the experiment | DMRG for the ground states, exact evolution for two and four ions | Closer to the data for the three nearest pairs of ten ions, but only because it allows too few phonons. The curve for two ions is drawn 0.2 kHz too far to the left. |

![Correlation of the two central ions against the coupling for chains of 2, 6, 10, 14 and 16 ions, measured and calculated](paper/fig2.png)

Circles are the experiment, and lines the calculations. For two ions the data lie near the ground state (blue) or above it. In the longer chains they stay below the calculated curves at strong coupling.

This folder follows the [Agentic Publication Protocol](https://agenticpapers.app) 1.1.0. Open it in a coding agent that reads `AGENTS.md` and ask about the comparison. It is a draft: there is no tagged release, and no human has checked the results.

- Set up: `environment/README.md`
- Reproduce the figures, the tables and the numbers: `code/figure-reproduction/README.md`
- Data and its origin: `data/README.md`
- Supplementary figures of the paper: `supplementary/figures.md`
- Checks and limits with their numbers: `supplementary/checks.md`
- Independent audit by an AI system: `supplementary/audit.md`

Terms are in `LICENSE`. Cite the experiment, and this comparison as

```bibtex
@misc{lu2026rabihubbard,
  author = {Lu, Sirui},
  title  = {Trapped ions in the Rabi-Hubbard model: four calculations and one experiment},
  year   = {2026},
  url    = {https://github.com/LionSR/physics/tree/main/reproductions/mei-2022-rabi-hubbard},
  note   = {Comparison with arXiv:2110.03227v3. Draft, version 0.1.0}
}
```
