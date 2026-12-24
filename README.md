# Physics

Papers in physics, each with the code and data behind it. Every folder in `papers/` is a complete publication in the [Agentic Publication Protocol](https://agenticpapers.app) (APP): open it in a coding agent that reads `AGENTS.md` and ask about the paper.

The papers are at different stages. The status column says how far each has been checked. AI assistants took part in the calculations and the writing; each paper says how.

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

## Read a paper with an agent

```sh
git clone https://github.com/LionSR/physics
cd physics/papers/hubbard-echo
claude   # or any agent that reads AGENTS.md
```

## Layout

Each paper owns its folder: manuscript, code, data, environment and license. No paper imports from another. [COLLECTION.md](COLLECTION.md) explains how several papers share one repository under a protocol written for one paper per repository, and how to add or release a paper.

Cite the individual paper with the BibTeX entry in its `AGENTS.md`. Each paper has its own `LICENSE`; the files outside `papers/` are under the Apache License 2.0.
