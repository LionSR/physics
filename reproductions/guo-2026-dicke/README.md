# Sixty ions coupled unequally to one vibration: four models and one experiment

Sirui Lu. Draft 0.1.0, December 2026. [Report](paper/report.md)

A comparison with the experiment of S.-A. Guo, J. Ye et al., *Quantum simulation of a nonuniform Dicke model in a two-dimensional trapped-ion crystal*, [arXiv:2603.27627v3](https://arxiv.org/abs/2603.27627v3). Lasers couple the spins of 60 ions to one vibration of the crystal. The coupling is not the same for all ions. The experiment shows how the spins evolve during 4 ms.

| Model | What it assumes | How it compares |
|---|---|---|
| Equal couplings | All ions have the same coupling, so their spins act as one large spin | Fails in the second half of the evolution. The spins stay tilted, and the total spin cannot fall. |
| Two or three groups | The ions of a group have the same coupling and the same phase | The mean spin returns and the total spin falls. The mean spin deviates by five to seven error bars on average, and by eight to ten in a second measurement. |
| Individual couplings | Every ion has its own coupling, read from a figure of the paper. The phases are not published and are assumed. | Deviates by about five error bars on average, and by about eight in the second measurement. The total spin ends too low. Both measurements come much closer if the field, the strength of the couplings and the detuning fluctuate and the couplings differ by only about half of the calibrated amount, but this is a fit with seven inputs. The mean spin of another crystal with 200 ions is described only in part. |
| Curves published with the experiment | One, two or three groups | The same model as ours, with unrounded inputs (85 Hz, printed as 0.09 kHz) and phases of the opposite sign. The deviations have a similar size. |

![Total spin against time in the experiment and in four models, and the two halves of the ions in the model with two groups](paper/fig3.png)

Circles are the experiment, and lines the models. Top: the total spin divided by its largest value. It cannot change if all couplings are equal. Bottom: in the model with two groups, both halves of the ions first return together. Then the weakly coupled half continues, while the strongly coupled half remains partly tilted.

This folder follows the [Agentic Publication Protocol](https://agenticpapers.app) 1.1.0. Open it in a coding agent that reads `AGENTS.md` and ask about the comparison. It is a draft: there is no tagged release, and no human has checked the results.

- Set up: `environment/README.md`
- Reproduce the figures, the tables and the numbers: `code/figure-reproduction/README.md`
- Data and its origin: `data/README.md`
- Figure by figure: `supplementary/panels.md`
- Checks and limits with their numbers: `supplementary/checks.md`
- Independent audit by an AI system: `supplementary/audit.md`

Terms are in `LICENSE`. Cite the experiment, and this comparison as

```bibtex
@misc{lu2026dicke,
  author = {Lu, Sirui},
  title  = {Sixty ions coupled unequally to one vibration: four models and one experiment},
  year   = {2026},
  url    = {https://github.com/LionSR/physics/tree/main/reproductions/guo-2026-dicke},
  note   = {Comparison with arXiv:2603.27627v3. Draft, version 0.1.0}
}
```
