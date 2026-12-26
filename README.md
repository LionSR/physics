# Physics

Papers in physics, and comparisons of theories with published experiments, each with the code and data behind it. Every folder in `papers/` and `reproductions/` is a complete publication in the [Agentic Publication Protocol](https://agenticpapers.app) (APP): open it in a coding agent that reads `AGENTS.md` and ask about it.
The website [sirui-lu.com/physics](https://sirui-lu.com/physics/) shows the same texts.

The folders are at different stages. The status column says how far each has been checked. AI assistants took part in the calculations and the writing; each folder says how.

## Papers

<!-- papers:begin -->
| Paper | Authors | Field | Version | Status |
|---|---|---|---|---|
| [Interaction-induced echo in a Hubbard quantum circuit](papers/hubbard-echo/) ([PDF](papers/hubbard-echo/paper/main.pdf)) | Sirui Lu | quantum-physics | 0.1.0 | Draft |
| [Symmetry and classical simulation of a 120-qubit Hubbard circuit](papers/majorana-moments/) ([PDF](papers/majorana-moments/paper/main.pdf)) | Sirui Lu | quantum-physics | 0.1.0 | Draft |
| [Local description of the spins around a moving dopant](papers/mobile-dopants/) ([PDF](papers/mobile-dopants/paper/main.pdf)) | Sirui Lu | condensed-matter | 0.1.0 | Draft |
| [Cooling free fermions in the presence of noise: exact results](papers/noisy-cooling/) ([PDF](papers/noisy-cooling/paper/main.pdf)) | Sirui Lu | quantum-physics | 0.1.0 | Draft |
| [Random bitstrings reproduce the Wilson-line signals of two Fermi-Hubbard quantum simulations](papers/wilson-lines/) ([PDF](papers/wilson-lines/paper/main.pdf)) | Sirui Lu | condensed-matter | 0.1.0 | Draft |
<!-- papers:end -->

"Draft" means that the authors have not released a version and nobody has audited the paper independently.

## Reproductions of experiments

Each folder compares one published experiment with one or more theories. [reproductions/README.md](reproductions/README.md) has the rules. The authors of the experiments are not involved.

<!-- reproductions:begin -->
| Experiment | Comparison | Theories | Version | Status |
|---|---|---|---|---|
| [Bourgund et al. (2025)](https://arxiv.org/abs/2312.14156v1) | [Holes in coupled Hubbard chains: four calculations and one experiment](reproductions/bourgund-2025-stripes/) ([report](reproductions/bourgund-2025-stripes/paper/report.md)) | Matrix product states, 8 × 3 sites (published); Tensor network of fermions (PEPS), exchange only, preliminary; Tensor network of fermions (PEPS), exchange and hopping over two chains, preliminary; Preparation in real time on small lattices, exact | 0.1.0 | Draft, audited 2026-12-26 |
| [Chalopin et al. (2026)](https://arxiv.org/abs/2412.17801v2) | [Spins of neighbouring atoms in the Hubbard model: four theories on twelve sites and one experiment](reproductions/chalopin-2026-pseudogap/) ([report](reproductions/chalopin-2026-pseudogap/paper/report.md)) | exact solution on twelve sites; spin-projected superpositions of determinants; real-time superpositions of determinants; single determinants; limit for mixtures of Gaussian states; determinant quantum Monte Carlo (published, sets the temperature) | 0.1.0 | Draft, audited 2026-12-24 |
| [Granet et al. (2025)](https://arxiv.org/abs/2511.02125v3) | [Pair correlations after a light pulse: a quantum computer and three calculations without noise](reproductions/granet-2025-light-pulse/) ([report](reproductions/granet-2025-light-pulse/paper/report.md)) | exact circuit (16 sites, no noise); same circuit without light; same pulse in 12 steps | 0.1.0 | Draft, audited 2026-12-24 |
| [Guo et al. (2026)](https://arxiv.org/abs/2603.27627v3) | [Sixty ions coupled unequally to one vibration: four models and one experiment](reproductions/guo-2026-dicke/) ([report](reproductions/guo-2026-dicke/paper/report.md)) | equal couplings; two or three groups of ions; individual couplings; curves published with the experiment | 0.1.0 | Draft, audited 2026-12-24 |
| [Liegener, Kofler et al. (2026)](https://arxiv.org/abs/2612.15713v1) | [Breaking an SU(2) string on one plaquette: the experiment and the theory without a cutoff](reproductions/liegener-2026-string/) ([report](reproductions/liegener-2026-string/paper/report.md)) | SU(2) with two values of the flux; full SU(2); Z2 with adjusted couplings | 0.1.0 | Draft, audited 2026-12-25 |
| [Mei et al. (2022)](https://arxiv.org/abs/2110.03227v3) | [Trapped ions in the Rabi-Hubbard model: four calculations and one experiment](reproductions/mei-2022-rabi-hubbard/) ([report](reproductions/mei-2022-rabi-hubbard/paper/report.md)) | exact solution (two and four ions); density-matrix renormalization group; variational state without a limit on phonons; harmonic approximation; calculations published with the experiment | 0.1.0 | Draft, audited 2026-12-24 |
| [Qiu, Groth et al. (2026)](https://arxiv.org/abs/2612.33146v1) | [Spins around holes and doublons with diagonal hopping: three theories and one experiment](reproductions/qiu-2026-kinetic/) ([report](reproductions/qiu-2026-kinetic/paper/report.md)) | thermal equilibrium (Monte Carlo with signs); mixture of Gaussian states; tensor network (published) | 0.1.0 | Draft, audited 2026-12-24 |
| [Xu, Kendrick et al. (2023)](https://arxiv.org/abs/2212.13983v2) | [Spin correlations from the square to the triangular lattice: three theories and one experiment](reproductions/xu-2023-frustration/) ([report](reproductions/xu-2023-frustration/paper/report.md)) | mixture of Gaussian states, fixed spin axis; mixture of Gaussian states, averaged over all axes; Hubbard model, exact simulation (published) | 0.1.0 | Draft, audited 2026-12-24 |
| [Xu et al. (2025)](https://arxiv.org/abs/2502.00095v2) | [Virtual hops in a cold Hubbard antiferromagnet: three theories and one experiment](reproductions/xu-2025-cooling/) ([report](reproductions/xu-2025-cooling/paper/report.md)) | Heisenberg model, spins only; Heisenberg model with virtual hops; Hubbard model, exact simulation (published) | 0.1.0 | Draft, audited 2026-12-24 |
| [Xu et al. (2025)](https://arxiv.org/abs/2502.00095v2) | [Dopants in a cold Hubbard antiferromagnet: four calculations and one experiment](reproductions/xu-2025-doping/) ([report](reproductions/xu-2025-doping/paper/report.md)) | Constrained-path Monte Carlo (published); Determinant Monte Carlo, exact (published); Diagrammatic Monte Carlo, series expansion (published); Tensor network of fermions (PEPS), preliminary | 0.1.0 | Draft, audited 2026-12-25 |
<!-- reproductions:end -->

"Audited" means that a person or an AI agent that did not write the comparison has checked it. The folder contains the report of the audit.

## Read with an agent

```sh
git clone https://github.com/LionSR/physics
cd physics/papers/hubbard-echo
claude   # or any agent that reads AGENTS.md
```

## Layout

Each paper and each reproduction owns its folder: manuscript, code, data, environment and license. No folder imports from another. [COLLECTION.md](COLLECTION.md) explains how several papers share one repository under a protocol written for one paper per repository, and how to add or release one.

Cite the individual paper or reproduction with the BibTeX entry in its `AGENTS.md`, and for a reproduction also the experiment. Each folder has its own `LICENSE`; the files outside `papers/` and `reproductions/` are under the Apache License 2.0.
