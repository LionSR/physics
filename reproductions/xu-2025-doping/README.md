# Dopants in a cold Hubbard antiferromagnet: four calculations and one experiment

Sirui Lu. Draft 0.1.0, December 2026. [Report](paper/report.md)

A comparison with the experiment of M. Xu et al., *A neutral-atom Hubbard quantum simulator in the cryogenic regime*, [Nature **642**, 909 (2025)](https://doi.org/10.1038/s41586-025-09112-w), [arXiv:2502.00095v2](https://arxiv.org/abs/2502.00095v2). In a cold Hubbard magnet neighbouring spins alternate. The experiment removes some of the atoms and measures how this order fades, at temperatures where the usual exact simulation fails.

| Calculation | What it assumes | How it compares |
|---|---|---|
| Constrained-path Monte Carlo, published with the experiment | Leaves out a part of the contributions to avoid the sign problem | Agrees between nearest neighbours. At the next three distances it is weaker than the experiment. |
| Determinant Monte Carlo, published with the experiment | Exact, but only possible at higher temperatures | Agrees with a measurement on warmer atoms at $T=0.25t$. It shows that the constrained-path result is too weak at the distance √2, and for dopings below 10% also at the distances 2 and √5. |
| Series expansion (diagrammatic Monte Carlo), published by [B. Currie et al.](https://arxiv.org/abs/2508.18041) | Exact in principle, sums a series in the repulsion for an infinite lattice | Agrees with the cold atoms at the distances 1 and √2, where it was published. At √2 it shows that the constrained-path result is too weak. For longer distances it gives only a sum, which does not support the excess of the experiment. |
| Tensor network, preliminary | Limits the entanglement of the state, has no sign problem | Not decided yet for the longer distances. With large bonds it reproduces the exact correlations without holes, away from the edge. With holes it gives approximate ground states, whose correlations depend on the start, on the optimization of the tensors and, on a small lattice, on the region of the average. Those with the lowest energy have stripes. |

![Excess over the approximate simulation at four distances, for cold and for warmer atoms](paper/fig2.png)

Spin correlation minus the constrained-path simulation at four distances. Left: experiment with cold atoms (circles), series expansion (green) and tensor network (blue) for three arrangements of the holes, and on a smaller lattice after a further optimization (crosses). Right: experiment with warmer atoms (circles), series expansion (filled green symbols) and exact simulation (open green symbols).

This folder follows the [Agentic Publication Protocol](https://agenticpapers.app) 1.1.0. Open it in a coding agent that reads `AGENTS.md` and ask about the comparison. It is a draft: the results of the tensor network are preliminary, there is no tagged release, and no human has checked the results.

- Set up: `environment/README.md`
- Reproduce the figures, the tables and the numbers: `code/figure-reproduction/README.md`
- Data and its origin: `data/README.md`
- Checks with their numbers: `supplementary/checks.md`
- Independent audit by an AI system: `supplementary/audit.md`

The case without doping is a separate comparison: [xu-2025-cooling](../xu-2025-cooling).

Terms are in `LICENSE`. Cite the experiment, and this comparison as

```bibtex
@misc{lu2026dopants,
  author = {Lu, Sirui},
  title  = {Dopants in a cold Hubbard antiferromagnet: four calculations and one experiment},
  year   = {2026},
  url    = {https://github.com/LionSR/physics/tree/main/reproductions/xu-2025-doping},
  note   = {Comparison with arXiv:2502.00095v2. Draft, version 0.1.0}
}
```
