# Pair correlations after a light pulse: a quantum computer and three calculations without noise

Sirui Lu. Draft 0.1.0, December 2026. [Report](paper/report.md)

A comparison with the experiment of E. Granet et al., *Superconducting pairing correlations on a trapped-ion quantum computer*, [arXiv:2511.02125v3](https://arxiv.org/abs/2511.02125v3). A light pulse acts on an insulator whose electrons cannot move freely because they repel each other. The pulse creates pairs of electrons on single sites (doublons), and the quantum computer measures the phase relation between pairs on different sites.

| Calculation | What it assumes | How it compares |
|---|---|---|
| Exact circuit | The gates of the experiment without noise, on 16 sites instead of 36 | Agrees with seven of the eight values that the authors corrected for noise. |
| Circuit without light | The same gates with the field switched off, which the device did not run | More than half of the increase remains. The doublon density, the correlation between diagonal neighbours and the difference between the directions along and across the field do not fit. |
| Pulse in 12 steps | The same pulse in shorter time steps, which the device did not run | Directly after the pulse, the correlation summed over all distances is about a third of the value in two steps. Later it is about four fifths or more. |

![Four panels with averages of the pair correlation against time, on the device and in the three calculations](paper/fig1.png)

Circles are the device, with raw values filled and values corrected for noise open. Squares, triangles and diamonds are the three calculations. The pulse acts during the shaded time.

The signs of the correlations are the reverse of those in η pairing, the kind of superconductivity to which the paper assigns them.

This folder follows the [Agentic Publication Protocol](https://agenticpapers.app) 1.1.0. Open it in a coding agent that reads `AGENTS.md` and ask about the comparison. It is a draft: there is no tagged release, and no human has checked the results.

- Set up: `environment/README.md`
- Reproduce the figures, the tables and the numbers: `code/figure-reproduction/README.md`
- Data and its origin: `data/README.md`
- Panel by panel: `supplementary/panels.md`
- Checks and limits with their numbers: `supplementary/checks.md`
- Independent audit by an AI system: `supplementary/audit.md`

Terms are in `LICENSE`. Cite the experiment, and this comparison as

```bibtex
@misc{lu2026lightpulse,
  author = {Lu, Sirui},
  title  = {Pair correlations after a light pulse: a quantum computer and three calculations without noise},
  year   = {2026},
  url    = {https://github.com/LionSR/physics/tree/main/reproductions/granet-2025-light-pulse},
  note   = {Comparison with arXiv:2511.02125v3. Draft, version 0.1.0}
}
```
