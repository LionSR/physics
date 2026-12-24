# Symmetry and classical simulation of a 120-qubit Hubbard circuit

Sirui Lu. Draft 0.1.0, December 2026. [Paper (PDF)](paper/main.pdf)

Two-page letter. A quantum processor with 120 qubits evolved interacting electrons on a chain of 60 sites. The letter proves an exact symmetry of its circuit: all outcomes keep their probabilities when the interaction phase grows by pi. At this phase the circuit runs all its gates but has the outcomes of electrons without interaction, which gives an exact test for processors of any size. The letter also explains why the measured averages can be computed in seconds on one CPU core.

This folder follows the [Agentic Publication Protocol](https://agenticpapers.app) 1.1.0. Open it in a coding agent that reads `AGENTS.md` and ask about the paper. It is an APP-structured candidate, not a verified publication: there is no tagged release or manifest yet, and no human has checked the results.

- Set up: `environment/README.md`
- Reproduce the figure, the table and the numbers: `code/figure-reproduction/README.md`
- Run the solver: `code/src/README.md`
- Data and its origin: `data/README.md`
- Proofs and method: `supplementary/symmetry.md`, `supplementary/method.md`
- Weak points: `supplementary/limitations.md`
- Test your own circuit or program: `skills/phase-flip-test/SKILL.md`

Terms are in `LICENSE`. Cite as

```bibtex
@misc{lu2026moments,
  author = {Lu, Sirui},
  title  = {Symmetry and classical simulation of a 120-qubit Hubbard circuit},
  year   = {2026},
  url    = {https://github.com/LionSR/physics/tree/main/papers/majorana-moments},
  note   = {Draft, version 0.1.0}
}
```
