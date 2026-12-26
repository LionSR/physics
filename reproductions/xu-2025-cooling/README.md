# Virtual hops in a cold Hubbard antiferromagnet: three theories and one experiment

Sirui Lu. Draft 0.1.0, December 2026. [Report](paper/report.md)

A comparison with the experiment of M. Xu et al., *A neutral-atom Hubbard quantum simulator in the cryogenic regime*, [Nature **642**, 909 (2025)](https://doi.org/10.1038/s41586-025-09112-w), [arXiv:2502.00095v2](https://arxiv.org/abs/2502.00095v2). Atoms in an optical lattice are cooled until neighbouring spins alternate over the whole observed region. The atoms still hop to a neighbouring site and back, and an image that catches such a virtual hop misses two spins.

| Theory | What it assumes | How it compares |
|---|---|---|
| Heisenberg model, spins only | Every atom stays on its site, and the image shows its spin | Too strong at all distances at the published temperature. At $T=0.15t$ only nearest neighbours clearly disagree. |
| Heisenberg model with virtual hops | The same spin state, but the image can catch an atom during a virtual hop | Agrees at most distances at the published temperature. The correction is too large at short distances. |
| Hubbard model, exact simulation, published with the experiment | Equilibrium of the full model on 12 × 12 sites | Agrees best. It also provides the temperature. |

![Sketch of a virtual hop, and the spin correlation against distance, measured and in the three theories](paper/fig1.png)

Left: a virtual hop, which the image shows as two empty sites. Centre: the measured spin correlation (circles) and the three theories (lines). Right: theory minus experiment.

This folder follows the [Agentic Publication Protocol](https://agenticpapers.app) 1.1.0. Open it in a coding agent that reads `AGENTS.md` and ask about the comparison. It is a draft: there is no tagged release, and no human has checked the results.

- Set up: `environment/README.md`
- Reproduce the figures, the table and the numbers: `code/figure-reproduction/README.md`
- Data and its origin: `data/README.md`
- Derivation of the correction for virtual hops: `supplementary/virtual_hops.md`
- Proof of the limit for independent atoms: `supplementary/bound.md`
- Panel by panel: `supplementary/panels.md`
- Checks and limits with their numbers: `supplementary/checks.md`
- Independent audit by an AI system: `supplementary/audit.md`

Terms are in `LICENSE`. Cite the experiment, and this comparison as

```bibtex
@misc{lu2026virtual,
  author = {Lu, Sirui},
  title  = {Virtual hops in a cold Hubbard antiferromagnet: three theories and one experiment},
  year   = {2026},
  url    = {https://github.com/LionSR/physics/tree/main/reproductions/xu-2025-cooling},
  note   = {Comparison with arXiv:2502.00095v2. Draft, version 0.1.0}
}
```
