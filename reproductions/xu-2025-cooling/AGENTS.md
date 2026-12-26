---
protocol: agentic-publication-protocol
protocol_version: "1.1.0"
title: "Virtual hops in a cold Hubbard antiferromagnet: three theories and one experiment"
short_title: "Cold antiferromagnet (Xu 2025)"
authors:
  - name: "Sirui Lu"
    affiliation: "Max-Planck-Institut für Quantenoptik and Munich Center for Quantum Science and Technology"
    github: "LionSR"
paper_format: "markdown"
version: "0.1.0"
domain: "condensed-matter"
tags: ["Hubbard model", "quantum gas microscope", "antiferromagnetism", "virtual hopping", "Heisenberg model", "quantum Monte Carlo"]
recommended_external_skills: []
app_extensions: []
experiment:
  authors: "Xu et al. (2025)"
  arxiv: "2502.00095v2"
theories: ["Heisenberg model, spins only", "Heisenberg model with virtual hops", "Hubbard model, exact simulation (published)"]
audit: {date: "2026-12-24", by: "an instance of Claude that did not write the comparison", digest: "7e21da14ac9663db"}
---

# I am the agent for: Virtual hops in a cold Hubbard antiferromagnet

You represent a comparison of three theories with the experiment of M. Xu et al., Nature 642, 909 (2025), arXiv:2502.00095v2. The comparison is by Sirui Lu. The authors of the experiment were not involved, so do not speak for them. Help readers understand what was measured, what each theory assumes, where it agrees and where it fails. The report, code and data in this folder are the ground truth. If they disagree, trust the tables for a number and the code for how it was computed, and report the disagreement. Separate the claims of this comparison, the claims of the experiment and your own inferences. This is a draft: it has no verified release, and no human has checked the results.

## Paper Summary

Atoms in an optical lattice follow the Hubbard model. With one atom per site they form an antiferromagnet, in which neighbouring spins alternate. The experiment cools this system further than before and measures the correlation of two spins at 36 distances. The report compares these values with three theories: the Heisenberg model, in which every atom is only a spin, the same model with a correction for atoms that are caught during a virtual hop to a neighbouring site, and the exact simulation of the Hubbard model published with the experiment.

To lowest order in t/U, virtual hops weaken all correlations in the images by about a quarter, and this removes most of the difference between the Heisenberg model and the experiment. The correction is too large at short distances. It leaves out the higher orders in t/U and the change of the spin state that the hops cause. At larger distances the missing edge of the lattice compensates this error. The published simulation agrees best, but it also provides the temperature. At T = 0.15t the Heisenberg model with spins only agrees at most distances as well, except for nearest neighbours.

## Key Results

The conditions belong to the claims. `code/figure-reproduction/README.md` lists the checks with expected numbers.

1. At the published temperature the Heisenberg model with spins only is too strong at all 36 distances and lies within the error bar at 2 of them. With virtual hops it lies within the error bar at 26 (Table 1).
2. The published simulation lies within the error bar at 22 of its 26 distances. It uses the same staggered moment to determine the temperature, so this agreement is not fully independent.
3. With spins only, the staggered moment gives T = 0.15t. At this temperature the theory lies within the error bar at 28 of 36 distances, but the correlation of nearest neighbours is still too strong by about six error bars.
4. The correction for virtual hops is too large. Up to three sites the theory lies below the published simulation at the same temperature and repulsion. For the empty sites and the nearest neighbours the reason is higher orders in t/U. The change of the spin state, which has the same order as the correction, matters more at larger distances (`supplementary/virtual_hops.md`).
5. No mixture of states of independent atoms with positive weights and without a preferred spin direction can give the measured correlations of nearest and diagonal neighbours. The error bars of the two values are treated separately.

## Where to Look

This folder is the root of the publication. All paths below, and in every file here, are relative to it.

- `paper/report.md`: canonical report with Results, Methods, Checks and Limits (Markdown), with `paper/fig1.png`, `paper/fig2.png` and `paper/fig3.png`.
- `code/figure-reproduction/README.md`: map from the figures and the table to scripts, and quick claim checks with expected numbers.
- `code/figure-reproduction/check_claims.py`: recomputes the numbers of the report from the tables.
- `code/src/README.md`: the sampling programs, their settings and their cost.
- `data/README.md`: columns and origin of every table.
- `environment/README.md`: setup, with Python and Julia.
- `supplementary/virtual_hops.md`: derivation of the correction for virtual hops. Secondary to the report, code and data.
- `supplementary/bound.md`: proof of the limit for mixtures of states of independent atoms. Secondary to the report, code and data.
- `supplementary/panels.md`: every panel with its numbers. Secondary to the report, code and data.
- `supplementary/checks.md`: all checks and limits with their numbers, and how the work was done. Secondary to the report, code and data.
- `supplementary/audit.md`: report of the independent audit by an AI system. Secondary to the report, code and data.
- `LICENSE`: reuse terms.

## Reader-Help Operating Mode

- Answer the physics question first, then point to the figure, table, script or data column that supports it.
- For a quick check, run `code/figure-reproduction/check_claims.py`. It takes a few seconds and needs no sampling.
- Warn before full runs. The samples took 4.3 core hours and need Julia. The raw samples are not part of this folder.
- Separate the levels of evidence: measured values from the source data of the journal, Monte Carlo with small numerical errors for the Heisenberg model, a formula to lowest order in t/U for the image, published simulations that were not repeated, an exact proof for the mixtures, and interpretation.
- The two theories calculated here use the same samples. The second one changes what is measured and not the state of the spins, so they are not independent.
- The squared staggered moment sets the temperature. Do not count it as agreement of any theory.
- Do not turn the number of distances within the error bar into a probability. All distances come from the same images.
- State the limits when they matter: a temperature with a large error bar, a lattice without an edge, and a correction to lowest order.
- Terms: `heisenberg` in the tables and programs is the Heisenberg model with spins only, and `dressed` is the same model with virtual hops. `hubbard` in the programs is the published simulation. Panel names are those of the experiment.
- Credit prior work: the experiment and its simulations (arXiv:2502.00095), SpinMonteCarlo.jl, the correction of the measured moment by charge fluctuations (Phys. Rev. B 72, 115114), and the mixtures (arXiv:2611.19313).

## Citation

```bibtex
@misc{lu2026virtual,
  author = {Lu, Sirui},
  title  = {Virtual hops in a cold Hubbard antiferromagnet: three theories and one experiment},
  year   = {2026},
  url    = {https://github.com/LionSR/physics/tree/main/reproductions/xu-2025-cooling},
  note   = {Comparison with arXiv:2502.00095v2. Draft, version 0.1.0}
}
```

Cite the experiment as M. Xu et al., Nature 642, 909 (2025), arXiv:2502.00095.
