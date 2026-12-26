# Spin correlations from the square to the triangular lattice: three theories and one experiment

Sirui Lu. Draft 0.1.0, December 2026. [Report](paper/report.md)

A comparison with the experiment of M. Xu, L. H. Kendrick et al., *Frustration- and doping-induced magnetism in a Fermi-Hubbard simulator*, Nature **620**, 971 (2023), [arXiv:2212.13983v2](https://arxiv.org/abs/2212.13983v2). Atoms in an optical lattice prefer opposite spins on neighbouring sites. A hopping along one diagonal turns the square lattice into a triangular one, where not all neighbours can be opposite. The experiment shows how the pattern of the spins changes on the way.

| Theory | What it assumes | How it compares |
|---|---|---|
| Mixture of Gaussian states, fixed spin axis | Every member of the mixture is a state of independent atoms, with a positive weight. All spins point along the measured axis. | Right pattern, and the correlation along the diagonal changes its sign between the same two of five lattices as in the experiment. The correlations are too strong and reach too far, above all near the square lattice. |
| The same mixture, averaged over all axes | No direction of the spins is preferred, as the model requires. | The same pattern. Neighbouring spins have only about half of the measured correlation. For the other pairs this version is on average closer to the experiment. |
| Hubbard model, exact simulation, published with the experiment | Equilibrium of the full model on 8 × 8 sites. The authors chose the temperature such that it gives the measured correlation of axial neighbours. | We compare the structure factor on two lattices. The simulation follows it much more closely than the mixture. |

![Spin correlations of three pairs of sites against the diagonal hopping, measured and in both versions of the mixture](paper/fig1.png)

Circles are the experiment, and lines the two versions of the mixture. The square lattice is on the left of each panel and the triangular one on the right. The sketches show which spins are compared.

This folder follows the [Agentic Publication Protocol](https://agenticpapers.app) 1.1.0. Open it in a coding agent that reads `AGENTS.md` and ask about the comparison. It is a draft: there is no tagged release, and no human has checked the results.

- Set up: `environment/README.md`
- Reproduce the figures, the table and the numbers: `code/figure-reproduction/README.md`
- Data and its origin: `data/README.md`
- Panel by panel: `supplementary/panels.md`
- Symmetry, change of sign and Ising magnet: `supplementary/derivations.md`
- Checks and limits with their numbers: `supplementary/checks.md`
- Independent audit by an AI system: `supplementary/audit.md`

Terms are in `LICENSE`. Cite the experiment, and this comparison as

```bibtex
@misc{lu2026frustration,
  author = {Lu, Sirui},
  title  = {Spin correlations from the square to the triangular lattice: three theories and one experiment},
  year   = {2026},
  url    = {https://github.com/LionSR/physics/tree/main/reproductions/xu-2023-frustration},
  note   = {Comparison with arXiv:2212.13983v2. Draft, version 0.1.0}
}
```
