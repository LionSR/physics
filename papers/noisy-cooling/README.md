# Cooling free fermions in the presence of noise: exact results

Sirui Lu. Draft 0.1.0, December 2026. [Paper (PDF)](paper/main.pdf)

Cooling algorithms couple a system repeatedly to a bath that is reset after each cycle. For free fermions, each mode is equivalent to two independent two-level systems. The paper uses this to solve a cooling algorithm with random cycle times and bath frequencies exactly, including noise, to extend it to thermal states, and to compare how the lowest energy scales with the noise rate in three protocols.

What differs from earlier work:

- The mapping to two-level systems and the single cycle for ground and thermal states are from [arXiv:2611.07021](https://arxiv.org/abs/2611.07021). The random protocol and its kappa^(1/3) scaling at weak coupling are from [arXiv:2606.20551](https://arxiv.org/abs/2606.20551).
- New here: the stationary state of the random protocol for any coupling and noise rate, its extension to thermal states with constant coupling, and the lowest energy at a given noise rate for a sweep and for the single cycle.

Table II of the paper compares the protocols one by one. The calculations use [gaussianx](https://github.com/LionSR/gaussianx).

This folder follows the [Agentic Publication Protocol](https://agenticpapers.app) 1.1.0. Open it in a coding agent that reads `AGENTS.md` and ask about the paper. It is an APP-structured candidate, not a verified publication: there is no tagged release or manifest yet, and nobody has audited it independently.

- Set up: `environment/README.md`
- Reproduce the figures: `code/figure-reproduction/README.md`
- Code and checks: `code/src/README.md`
- Data: `data/README.md`

Cite as given in `AGENTS.md`. Terms are in `LICENSE`.
