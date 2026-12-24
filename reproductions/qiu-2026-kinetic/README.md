# Spins around holes and doublons with diagonal hopping: three theories and one experiment

Sirui Lu. Draft 0.1.0, December 2026. [Report](paper/report.md)

A comparison with the experiment of L. Qiu, R. Groth et al., *Imaging the Interplay of Kinetic and Superexchange Magnetism in the t–t′ Hubbard Model*, [arXiv:2612.33146v1](https://arxiv.org/abs/2612.33146v1). Atoms in an optical lattice hop to neighbouring sites and, more weakly, along the diagonals. The experiment shows how empty sites (holes) and doubly occupied sites (doublons) rearrange the spins around them.

| Theory | What it assumes | How it compares |
|---|---|---|
| Thermal equilibrium, by Monte Carlo with signs | Hubbard model in equilibrium on 8 × 8 sites at the temperature of the experiment | Explains the main trends. Across a hole the measured spins are more antiparallel. |
| Mixture of Gaussian states | Every member of the mixture is a state of independent atoms, with a positive weight | Half of the correlation between neighbours at half filling, and no antiparallel spins across a dopant. |
| Tensor network, published with the experiment | Equilibrium on a 16 × 4 cylinder, drawn below for temperatures from 0.20 to 0.33 times the hopping energy | Gives the same temperatures as our calculation for holes, and temperatures that are too low for doublons. |

![Nine spin correlations against doping, measured and in the three theories](paper/fig1.png)

Circles are the experiment, and lines the three theories. The light bands show the published tensor network for a range of temperatures. Holes are on the left of each panel and doublons on the right. The sketches show which spins are compared.

This folder follows the [Agentic Publication Protocol](https://agenticpapers.app) 1.1.0. Open it in a coding agent that reads `AGENTS.md` and ask about the comparison. It is a draft: there is no tagged release, and no human has checked the results.

- Set up: `environment/README.md`
- Reproduce the figures, the table and the numbers: `code/figure-reproduction/README.md`
- Data and its origin: `data/README.md`
- Panel by panel: `supplementary/panels.md`
- Checks and limits with their numbers: `supplementary/checks.md`
- Independent audit by an AI system: `supplementary/audit.md`

Terms are in `LICENSE`. Cite the experiment, and this comparison as

```bibtex
@misc{lu2026kinetic,
  author = {Lu, Sirui},
  title  = {Spins around holes and doublons with diagonal hopping: three theories and one experiment},
  year   = {2026},
  url    = {https://github.com/LionSR/physics/tree/main/reproductions/qiu-2026-kinetic},
  note   = {Comparison with arXiv:2612.33146v1. Draft, version 0.1.0}
}
```
