---
name: random-bitstring-test
description: Test whether an observable computed from measured bitstrings of a fermionic quantum simulation follows from local averages alone. Use it when a reader wants to repeat the test of this paper on other samples, or on another observable than the holon-doublon line.
---

# Random-bitstring test

The paper asks how much of a many-body observable comes from the measured samples and how much from their local averages. This skill applies the same test to samples that the reader provides. It is a tool and not a claim of the paper. The method is described in `paper/main.tex`, Methods, "Random bitstrings" and "Shuffled samples".

## What you need

- The setup of `environment/README.md`, including `make -C code/cpp`.
- Samples as an integer array of shape `(shots, 2, sites)` with the occupations 0 and 1 of the up and the down spins. All shots must have the same number of up spins, and all the same number of down spins. Drop the others first and say how many that were.
- The numbering of the sites. On an open `Lx` x `Ly` lattice the site `(x, y)` has the number `Ly * x + y`. For a torus use `Torus.neighbour_pairs` in `code/hdlines/torus.py`, where it has the number `x + Lx * y`.
- The local averages that the random bitstrings should share. By default they are those of the samples.

## Steps

1. Run the example below once without changes, to see that the setup works.
2. Replace `samples` and `groups` by the data. The groups are the independent units. Shots from one compiled circuit share its errors, so on a device a unit is a circuit and not a shot. `groups` holds the number of its unit for every shot, and the example finds the units by itself.
3. Replace `line` by the observable, a function that takes samples and returns numbers. If it is a connected correlation, compute all its averages inside this function. The section "Another observable" shows this for the string contrast.
4. Look at the largest deviation of a constraint first. Up to about 0.01 is normal for exact local averages. A much larger value means that no set of bitstrings has these averages, as for the published values at U = 8, or that the fit did not converge. The comparison is then uncertain.
5. Compare the two results through their difference. The example leaves out one group at a time, repeats the whole comparison and takes the jackknife error. The errors of the two single results are not enough, because the noise of the local averages moves both together. This error is on the safe side: every repetition draws its own random bitstrings, and with G groups the jackknife multiplies their noise by sqrt(G - 1). If a small difference matters or there are many groups, average the random line over several values of `seed` in `matched_samples`. More samples (`n_samples`) help less, because the fit has noise of its own.
6. Repeat the test with `opposite_spins=False` if the mitigation constrains only the densities, the on-site correlations and the neighbours of equal spin. A difference between the two sets shows which local averages matter.
7. With few shots, or without trusted local averages, look at the shuffled samples instead. Shuffling the sites removes every relation between positions, so it is a cruder test. Device noise acts in the same way, and agreement does not exclude a signal in the ideal state.

If an error mitigation has corrected the local averages, use the corrected values in `matched_samples`, and compare with the mitigated observable. This is the observable of the samples reweighted to the same averages (`lbfgs` in `code/hdlines/reweighting.py`, then `line(samples, weights)`), not that of the raw samples. The paper then uses `fit` in `code/hdlines/random_model.py` with the penalty 1e-3. Corrected densities may not add up to the particle numbers. For square lattices `feasible` in the same file shifts them as in the paper.

## Example

Exact samples of the open 5 x 4 lattice of the paper at U = 0 and t = 1 stand for the data, so nothing is downloaded. Run the example from the folder of this paper with `.venv/bin/python`. It takes about half a minute on eight cores.

```python
import sys
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, "code")
import numpy as np
from hdlines.lattice import LineEstimator, averages, constrained_pairs
from hdlines.open_lattice import OpenLattice
from hdlines.random_model import matched_samples
from hdlines.torus import shuffle_sites

Lx, Ly = 5, 4
chains = OpenLattice(Lx, Ly, "0").sample_free(1.0, threads=8, chains=4, burn_in=2000, keep=1500, stride=10, seed=1)
samples = chains.reshape(-1, 2, Lx * Ly)
groups = np.arange(len(samples)) * 8 // len(samples)  # eight groups of four Markov chains

pairs, line = constrained_pairs(Lx, opposite_spins=True, Ly=Ly), LineEstimator(Lx, Ly)


def compare(kept):
    """The observable of the samples, of random bitstrings with their local averages, and of the shuffled samples."""
    random, missed = matched_samples(averages(kept, pairs), pairs, seed=1)
    shuffled = shuffle_sites(kept, np.random.default_rng(1))
    return np.array([line(kept), line(random), line(shuffled)]), missed


with ThreadPoolExecutor(8) as pool:
    results = list(pool.map(compare, [samples] + [samples[groups != g] for g in np.unique(groups)]))
print("largest deviation of a constraint:", round(results[0][1], 4))
values = np.array([v for v, _ in results])


def show(name, v):
    """Result of all samples and jackknife error from the results without one group."""
    G = len(v) - 1
    error = ((G - 1) * v[1:].var(0)) ** 0.5
    print(f"{name:16}", v[0].round(4), "+-", error.round(4))


for k, name in enumerate(("data", "random", "shuffled")):
    show(name, values[:, k])
show("data - random", values[:, 0] - values[:, 1])
show("the same, summed", (values[:, 0] - values[:, 1]).sum(-1, keepdims=True))
```

The columns are the distances 3 to 7, and a shot without a pair counts as zero. Expected: 0.0176, 0.0290, 0.0359, 0.0372 and 0.0190 for the data, 0.0153, 0.0267, 0.0352, 0.0364 and 0.0190 for the random bitstrings, and about half of the values of the data for the shuffled samples. The random bitstrings give 96% of the sum over the distances, as in Supplementary Table 4 (95% averaged over times). The difference of the sums is 0.0061(22).

## Another observable

For the string contrast of the paper, a correlation of three points, replace the lines from `Lx, Ly = 5, 4` to `pairs, line = ...` by these:

```python
from hdlines import contrast, state_vector

samples = state_vector.neel_circuit(4, 0, (0.4,), threads=4)[0.4]  # Neel state with two holes, 4 x 4, U = 0
groups = np.arange(len(samples)) * 8 // len(samples)
pairs, P = constrained_pairs(4, opposite_spins=True), contrast.Pairs(4)


def line(samples):
    return contrast.contrast([contrast.sums(samples, P)], P)
```

The columns are now the distances 2, 3 and 4. Expected: -0.0742(4), -0.0354(4) and -0.0072(5) for the data, and zero within 0.002 for the random bitstrings and the shuffled samples. So this correlation does not follow from local averages.

`contrast.Pairs` knows only square lattices, with the site `(x, y)` at the number `L * x + y`. It measures every spin relative to a Neel pattern with an up spin at the site (0, 0). The string contrast is therefore made for states that start from this pattern. It is zero for every state that stays the same when up and down spins are exchanged, such as those that start from the singlets of the 72-qubit or the triplets of the trapped-ion experiment. There a zero says nothing about local averages, and another correlation is needed.

## How to read the result

- If the random bitstrings give the measured value within the error of the difference, this value is no evidence for anything beyond the local averages. It does not show that nothing else is there. In the exact state of Fig. 3 at U = 4 the line per sample agrees within 3%, although distant pairs are 8 to 10% rarer. So look at the number of pairs and at the average over pairs as well (`LineEstimator.sums` returns both).
- Agreement says nothing about the accuracy of the local averages themselves.
- A difference alone is no evidence of a force. It also exists at U = 0, as in this example. For the line, divide every result by its own share of samples that contain a pair, take the difference, and compare its growth with the number of bonds M - 2, as the Discussion of the paper suggests. Growth faster than the bonds is no proof either: the paper finds it at early times and leaves its origin open.
- Say which average is used, per sample or per pair. Samples without a pair hide the growth with distance on small lattices.
