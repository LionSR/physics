# Spins of neighbouring atoms in the Hubbard model: four theories on twelve sites and one experiment

Sirui Lu. Draft 0.1.0, December 2026. [Report](paper/report.md)

A comparison with the experiment of T. Chalopin et al., *Observation of emergent scaling of spin-charge correlations at the onset of the pseudogap*, [arXiv:2412.17801v2](https://arxiv.org/abs/2412.17801v2). Atoms in an optical lattice realize the Hubbard model, in which neighbouring spins tend to be antiparallel. The experiment shows how this order weakens with temperature and doping.

| Theory | What it assumes | How it compares |
|---|---|---|
| Exact solution | Thermal equilibrium on a periodic lattice of twelve sites | Near half filling it describes nearest neighbours, but diagonal neighbours are too strongly correlated by about half, because the lattice is small. |
| Spin-projected superpositions | Superpositions of Slater determinants with a definite total spin, on the same lattice | The closest to the exact solution at low temperature. The largest differences are 0.014 for nearest and 0.026 for diagonal neighbours. |
| Real-time superpositions | Superpositions of determinants from an evolution in real time, on the same lattice | Close to the exact solution above a temperature of about half the hopping, but only along the spin axis of the first arrangement. Below, the order is far too strong near half filling. |
| Single determinants | Independent atoms, starting from every arrangement on the same lattice | As the real-time superpositions. The errors are slightly larger on average and almost twice as large at high temperature. |
| Limit for mixtures of Gaussian states | Independent atoms in every member of the mixture, and no preferred spin direction | Violated by the measurement itself in 21 data sets near half filling and at low temperature. |
| Monte Carlo, published with the experiment | Thermal equilibrium on 16 × 16 or 10 × 10 sites | Its temperature was fitted to the same correlations, so its agreement is mainly a calibration. |

![Correlations of nearest and of diagonal neighbours against temperature at three dopings, measured and calculated](paper/fig1.png)

Circles and squares are the experiment, and lines the calculations. Nearest neighbours are in the upper row and diagonal neighbours in the lower one. The gray band is the published calculation that sets the temperature.

This folder follows the [Agentic Publication Protocol](https://agenticpapers.app) 1.1.0. Open it in a coding agent that reads `AGENTS.md` and ask about the comparison. It is a draft: there is no tagged release, and no human has checked the results.

- Set up: `environment/README.md`
- Reproduce the figures, the table and the numbers: `code/figure-reproduction/README.md`
- Data and its origin: `data/README.md`
- Panel by panel: `supplementary/panels.md`
- Proof of the limit for mixtures: `supplementary/bound.md`
- Checks and limits with their numbers: `supplementary/checks.md`
- Independent audit by an AI system: `supplementary/audit.md`

Terms are in `LICENSE`. Cite the experiment, and this comparison as

```bibtex
@misc{lu2026pseudogap,
  author = {Lu, Sirui},
  title  = {Spins of neighbouring atoms in the Hubbard model: four theories on twelve sites and one experiment},
  year   = {2026},
  url    = {https://github.com/LionSR/physics/tree/main/reproductions/chalopin-2026-pseudogap},
  note   = {Comparison with arXiv:2412.17801v2. Draft, version 0.1.0}
}
```
