# Breaking an SU(2) string on one plaquette: the experiment and the theory without a cutoff

Sirui Lu. Draft 0.1.0, December 2026. [Report](paper/report.md)

A comparison with the experiment of K. Liegener, F. Kofler et al., *Observation of string breaking in a minimal 2+1D non-Abelian lattice gauge theory with dynamical matter on a fluxonium quantum computer*, [arXiv:2612.15713v1](https://arxiv.org/abs/2612.15713v1). A string of flux joins two static charges and breaks when a pair of fermions screens them. The experiment keeps only two values of the flux on every link.

| Theory | What it assumes | How it compares |
|---|---|---|
| Two values of the flux, $j\leq1/2$ | The model that the experiment prepares. | Gives the published exact curves. The measured points follow it, with a magnetic energy of the broken string that is somewhat too small. |
| Full group SU(2) | The same model with all values of the flux. | At $g=1.14$ the string breaks at the mass 0.075 instead of 0.369. The calculated fall of the magnetic energy, the paper's criterion for SU(2), is 3% instead of 45%, and it becomes a rise above $g=1.21$. |
| Z$_2$, with adjusted couplings | The Abelian model of the paper. | The magnetic energy grows at the transition, and there are no particles above it. In full SU(2) the density there is 0.54 at $g=1.14$, so the density tells the theories apart if the reflection parity of the state is known. |

![Density of particles and magnetic energy against the mass, for four limits of the flux and from the experiment](paper/fig1.png)

Circles are the experiment, and the dashed line is its model. The orange line is the full theory.

This folder follows the [Agentic Publication Protocol](https://agenticpapers.app) 1.1.0. Open it in a coding agent that reads `AGENTS.md` and ask about the comparison. It is a draft: there is no tagged release, and no human has checked the results.

- Set up: `environment/README.md`
- Reproduce the figures and the numbers: `code/figure-reproduction/README.md`
- Data and its origin: `data/README.md`

Terms are in `LICENSE`. Cite the experiment, and this comparison as

```bibtex
@misc{lu2026string,
  author = {Lu, Sirui},
  title  = {Breaking an SU(2) string on one plaquette: the experiment and the theory without a cutoff},
  year   = {2026},
  url    = {https://github.com/LionSR/physics/tree/main/reproductions/liegener-2026-string},
  note   = {Comparison with arXiv:2612.15713v1. Draft, version 0.1.0}
}
```
