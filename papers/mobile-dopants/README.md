# Local description of the spins around a moving dopant

Sirui Lu. Draft 0.1.0, December 2026. [Paper (PDF)](paper/main.pdf)

Two-page note. In a recent experiment with cold atoms, two spins on opposite sides of a mobile dopant tend to be antiparallel, because they become neighbours when the dopant hops onto one of them. For one hole, the note calculates this effect from small pieces of the lattice. A snapshot of all spins gets a product of exact weights: one for every small window, and one for a cluster in which the hole moves. All weights are positive, and the cost grows linearly with the lattice. Gaussian states, in which every particle moves independently, miss the effect, even in the frame that moves with the hole. The test uses exact results on up to 20 sites in a model for strong interaction, which is not accurate enough near the hole for a comparison of numbers with the experiment.

This folder follows the [Agentic Publication Protocol](https://agenticpapers.app) 1.1.0. Open it in a coding agent that reads `AGENTS.md` and ask about the paper. It is an APP-structured candidate, not a verified publication: there is no tagged release or manifest yet, and no human has checked the results.

- Set up: `environment/README.md`
- Reproduce the figures, the table and the numbers: `code/figure-reproduction/README.md`
- Data and its origin: `data/README.md`
- Transformation, windows and superpositions: `supplementary/method.md`
- Weak points: `supplementary/limitations.md`
- Calculate the correlations for other parameters: `skills/local-weights/SKILL.md`

Terms are in `LICENSE`. Cite as

```bibtex
@misc{lu2026dopants,
  author = {Lu, Sirui},
  title  = {Local description of the spins around a moving dopant},
  year   = {2026},
  url    = {https://github.com/LionSR/physics/tree/main/papers/mobile-dopants},
  note   = {Draft, version 0.1.0}
}
```
