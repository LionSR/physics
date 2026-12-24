---
name: phase-flip-test
description: Test a quantum processor or a simulation program for the Hubbard circuit of this paper with its exact symmetry, by comparing runs with the interaction phases phi and phi + pi. Use it when a reader has samples of such a circuit, of any length and depth, and wants to know whether the two runs agree as they must.
---

# Phase-flip test

Without noise, every outcome of the circuit keeps its probability when pi is added to all interaction phases (Eq. 2). Two sets of samples, one for each case, must therefore agree up to statistics. The test needs no classical calculation of the circuit. It is a tool and not a claim of the paper.

## When it applies

- The chain is open, and the two spins hop on alternate bonds in alternate layers.
- Every step runs its two hopping layers in the opposite order to the step before, so that equal layers meet between two interactions. If all steps have the same order, or if both spins hop on the same bonds, the symmetry is lost. `code/src/circuit.py symmetry` shows both cases.
- The circuit starts from fixed occupations and ends with a measurement of all occupations.
- The hopping angles and the phases are free. They may differ from place to place and from step to step.

## Steps

1. Set up the environment (`environment/README.md`) and run the example without changes. It takes a few seconds.
2. Run your circuit twice, the second time with pi added to the phase of every interaction gate. With one qubit for every mode, this is one more CZ gate between the two qubits of every site in every step.
3. Replace the two calls of `sample` by your measured occupations, arrays of 0 and 1 with one row per shot and one column per mode. Treat both runs in the same way, for example when you discard shots with wrong particle numbers.
4. Look at the rms difference in standard errors. It is about 1 if the runs agree. `z_scores` takes all shots as independent. If several compiled circuits were used, take the scatter between the circuits as the error instead.
5. Compare the run with phase pi, whose partner has phase 0, with exact values as well. They are those of free electrons, and `free` in `code/src/circuit.py` gives them for the Neel state and the angles of the experiment, for any number of sites.

## Example

Exact outcomes of a chain of 8 sites after 30 steps stand for the processor.

```python
import sys

import numpy as np

sys.path.insert(0, "code/src")
from circuit import STEPS, evolve, exact, free, rmse
from pyscf.fci import cistring

sites, phase, shots = 8, 0.4, 20000
strings = cistring.make_strings(range(sites), sites // 2)
spins = strings[:, None] >> np.arange(sites) & 1  # occupations of one spin, for every string


def outcomes(phi):
    """Probabilities of all outcomes after the last step."""
    return np.abs(list(evolve(sites, [phi] * STEPS))[-1]) ** 2


def sample(p, rng):
    """Occupations, shots x modes, with the modes ordered up, down at site 0, up, down at site 1, ..."""
    up, down = np.divmod(rng.choice(len(p), shots, p=p / p.sum()), len(strings))
    return np.stack([spins[up], spins[down]], axis=-1).reshape(shots, -1)


def z_scores(a, b):
    """Differences of all <n_p> and <n_p n_q> between two sets of samples, in units of their standard error."""
    x, y = (s.T @ s / len(s) for s in (a, b))
    error = np.sqrt(x * (1 - x) / len(a) + y * (1 - y) / len(b))[np.triu_indices(len(x))]
    return (x - y)[np.triu_indices(len(x))][error > 0] / error[error > 0]


rng = np.random.default_rng(1)
p, flipped, other = (outcomes(phi) for phi in (phase, phase + np.pi, phase + 1))
print(f"largest change of a probability: {abs(p - flipped).max():.0e} for phase + pi, {abs(p - other).max():.2f} for phase + 1")
for name, q in (("phase + pi", flipped), ("phase + 1", other)):
    z = z_scores(sample(p, rng), sample(q, rng))
    print(f"{shots} samples each, {name}: rms difference {np.sqrt(np.mean(z**2)):.1f} standard errors")
print("averages at phase pi minus those of free electrons, rms:", *(f"{x:.0e}" for x in rmse(exact(sites, np.pi), free(sites))))
```

Expected: the probabilities change by less than 1e-15 for phase + pi and by 0.03 for phase + 1. The samples differ by 0.9 standard errors for phase + pi and by 15.5 for phase + 1. The averages at phase pi agree with those of free electrons within 1e-15.

## How to read the result

- If the runs differ by much more than the statistics, at least one of them is wrong.
- If they agree, errors that both runs share can still be there, for example wrong hopping angles. The comparison with free electrons finds those as well.
- After one step the outcomes do not depend on the phase at all. The test needs at least two steps.
- A pass says something about the circuit and not about the Hubbard model. The circuit follows this model only for phases well below pi/2.
