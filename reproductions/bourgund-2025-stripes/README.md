# Holes in coupled Hubbard chains: four calculations and one experiment

Sirui Lu. Draft 0.1.0, December 2026. [Report](paper/report.md)

A comparison with the experiment of D. Bourgund et al., *Formation of individual stripes in a mixed-dimensional cold-atom Fermi–Hubbard system*, [Nature **637**, 57 (2025)](https://doi.org/10.1038/s41586-024-08270-7), [arXiv:2312.14156v1](https://arxiv.org/abs/2312.14156v1). In the experiment atoms hop only along parallel chains, while their spins also couple between the chains. Missing atoms (holes) then attract each other across the chains. Not every empty site in an image is a hole, because atoms are lost and some sites hold two atoms. The table below assumes that these additional empty sites, about three out of ten, are at random places. Their places have not been published. The published mean density limits how many of them can sit next to sites with two atoms, and Table 2 of the report compares three cases within this limit.

| Calculation | What it assumes | How it compares |
|---|---|---|
| Matrix product states, published with the experiment | Three chains of eight sites, no hopping across the chains | Comes close to the measured attraction between neighbouring chains once it is evaluated like the images. Two chains apart it gives no attraction, while the experiment shows one, as its authors point out. |
| Tensor network, exchange only, preliminary | The same kind of coupling on 12 × 12 sites | Close to the published simulation. Two and three chains apart it stays below the experiment, by about two and three times the statistical error. |
| Tensor network, exchange and hopping, preliminary | Also contains the hopping over two chains that the potential does not suppress | Between neighbouring chains somewhat below the experiment. Two chains apart the holes should avoid each other, which the experiment does not show. |
| Preparation in real time | Exact evolution of up to 16 sites | At the end of the ramp the attraction between neighbouring chains is complete, but only about half of the repulsion two chains apart. This does not remove the difference to the experiment. |

![Correlation of the holes against the doping at four distances](paper/fig3.png)

Correlation of holes in neighbouring chains, on the diagonal, and two and three chains apart, against the doping. Circles: experiment. Lines: tensor network with the exchange only (blue) and with the hopping over two chains (red). Triangles: published simulation, evaluated like the experiment. The additional empty sites are at random places.

This folder follows the [Agentic Publication Protocol](https://agenticpapers.app) 1.1.0. Open it in a coding agent that reads `AGENTS.md` and ask about the comparison. It is a draft: the results of the tensor network are preliminary, there is no tagged release, and no human has checked the results.

- Set up: `environment/README.md`
- Reproduce the figures, the tables and the numbers: `code/figure-reproduction/README.md`
- Data and its origin: `data/README.md`
- Evidence, methods and checks in full: `supplementary/details.md`
- Numbers of the checks: `supplementary/checks.md`
- Independent audit by an AI system: `supplementary/audit.md`

Terms are in `LICENSE`. Cite the experiment, and this comparison as

```bibtex
@misc{lu2026holes,
  author = {Lu, Sirui},
  title  = {Holes in coupled Hubbard chains: four calculations and one experiment},
  year   = {2026},
  url    = {https://github.com/LionSR/physics/tree/main/reproductions/bourgund-2025-stripes},
  note   = {Comparison with arXiv:2312.14156v1. Draft, version 0.1.0}
}
```
