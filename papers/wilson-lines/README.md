# Random bitstrings reproduce the Wilson-line signals of two Fermi-Hubbard quantum simulations

Sirui Lu. Draft 0.1.0, December 2026. [Paper (PDF)](paper/main.pdf), [Supplementary Information (PDF)](paper/supplement.pdf)

Two quantum simulations of the Hubbard model, on 72 superconducting and 56 trapped-ion qubits, report signs of confinement: a sum of spin correlations along the lines between empty and doubly occupied sites grows with their distance. Random bitstrings show the same growth, because longer lines contain more bonds. For the 72-qubit data they share the local averages used in the error mitigation, and for the trapped ions they are the measured strings with their sites in random order. Exact states of 12 to 20 sites allow the test without noise: at U = 4 local averages give almost the whole late-time line for initial singlets and about four fifths of it for the triplets of the trapped-ion experiment. A three-point correlation that random bitstrings do not reproduce is a stricter test of such devices.

This folder follows the [Agentic Publication Protocol](https://agenticpapers.app) 1.1.0. Open it in a coding agent that reads `AGENTS.md` and ask about the paper. It is an APP-structured candidate, not a verified publication: there is no tagged release or manifest yet, and no human has checked the results.

- Set up: `environment/README.md`
- Reproduce the figures, tables and numbers: `code/figure-reproduction/README.md`
- Data and its origin: `data/README.md`
- Weak points: `supplementary/limitations.md`
- Repeat the test on your own samples: `skills/random-bitstring-test/SKILL.md`

Terms are in `LICENSE`. Cite as

```bibtex
@misc{lu2026wilsonlines,
  author = {Lu, Sirui},
  title  = {Random bitstrings reproduce the {Wilson}-line signals of two {Fermi-Hubbard} quantum simulations},
  year   = {2026},
  url    = {https://github.com/LionSR/physics/tree/main/papers/wilson-lines},
  note   = {Draft, version 0.1.0}
}
```
