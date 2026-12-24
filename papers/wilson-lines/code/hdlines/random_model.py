"""The random model: the most random samples with given local expectation values.

p(x) ~ exp(sum_k lambda_k O_k(x)) on all configurations with fixed particle numbers.
The observables O_k are the Z of all modes and the ZZ of the constrained pairs. The
parameters follow from Newton steps on Monte Carlo samples of the C++ sampler.
"""

import ctypes

import numpy as np

from .lattice import PARTICLES, LineEstimator, averages, constrained_pairs, features, unpack
from .paths import BUILD

NEWTON_SAMPLES = (20000,) * 8 + (60000,) * 6 + (150000,) * 4
SMALLEST_DENSITY = 0.004  # smallest doublon and holon density allowed as a constraint


def sample(n_sites, particles, pairs, parameters, n_samples, seed, sweeps=4, burn_in=400):
    """Samples of the model. `parameters` lists the 2N fields, then one coupling per pair."""
    library = ctypes.CDLL(str(BUILD / "librandom_model.so"))
    masks = np.empty((n_samples, 2), np.uint64)
    pairs = np.ascontiguousarray(pairs, np.int32)
    parameters = np.ascontiguousarray(parameters, np.float64)

    def pointer(array, kind):
        return array.ctypes.data_as(ctypes.POINTER(kind))

    fields, couplings = parameters[: 2 * n_sites], parameters[2 * n_sites :]
    library.sample_random_model.restype = None
    library.sample_random_model(
        n_sites,
        *particles,
        len(pairs),
        pointer(pairs, ctypes.c_int),
        pointer(fields, ctypes.c_double),
        pointer(couplings, ctypes.c_double),
        ctypes.c_long(n_samples),
        sweeps,
        burn_in,
        ctypes.c_uint64(seed),
        pointer(masks, ctypes.c_uint64),
    )
    return unpack(masks, n_sites)


def feasible(values, n_sites, particles):
    """Shift published values to values that samples with fixed particle numbers can have.

    The densities are shifted uniformly to the particle numbers. The on-site ZZ is
    raised where the doublon or holon density would fall below SMALLEST_DENSITY.
    """
    N, values = n_sites, values.copy()
    for spin, n in enumerate(particles):
        block = slice(spin * N, (spin + 1) * N)
        values[block] += (N - 2 * n - values[block].sum()) / N
    up, down = values[:N], values[N : 2 * N]
    L = round(N**0.5)
    on_site = slice(2 * N + 4 * L * (L - 1), 3 * N + 4 * L * (L - 1))
    lowest = np.maximum(-1 + up + down, -1 - up - down) + 4 * SMALLEST_DENSITY
    values[on_site] = np.maximum(values[on_site], lowest)
    return values


def fit(n_sites, particles, pairs, target, penalty, seed, schedule=NEWTON_SAMPLES, largest_step=0.6):
    """Parameters that reproduce `target`, averaged over the last four Newton steps."""
    parameters, last = np.zeros(2 * n_sites + len(pairs)), []
    for step, n_samples in enumerate(schedule):
        F = features(sample(n_sites, particles, pairs, parameters, n_samples, seed * 1000 + step), pairs)
        mean = F.mean(0)
        deviation = F - mean
        covariance = deviation.T @ deviation / n_samples
        covariance[np.diag_indices(len(covariance))] += penalty + 1e-9
        change = np.linalg.solve(covariance, target - mean - penalty * parameters)
        parameters = parameters + min(1.0, largest_step / np.abs(change).max()) * change
        if step >= len(schedule) - 4:
            last.append(parameters)
    return np.mean(last, 0)


def matched_samples(target, pairs, seed, n_samples=200000):
    """Samples of the model with the <Z> and <ZZ> of a noiseless state, and the largest deviation of a constraint."""
    N = (len(target) - len(pairs)) // 2
    particles = [round((N - target[spin * N : (spin + 1) * N].sum()) / 2) for spin in (0, 1)]
    if len(pairs) == N * (2 * N - 1):
        samples = samples_with_all_pairs(N, particles, pairs, target, seed, n_samples, first_steps=15, ramp=10)
    else:
        samples = sample(N, particles, pairs, fit(N, particles, pairs, target, 1e-4, seed), n_samples, 77)
    return samples, float(np.abs(averages(samples, pairs) - target).max())


def moments(samples, pairs):
    """Mean of all Z and ZZ and their covariance, in pieces because there are up to 1275 of them."""
    mean, square = 0.0, 0.0
    for part in np.array_split(samples, max(1, len(samples) // 10000)):
        F = features(part, pairs).astype(np.float32)
        mean = mean + F.sum(0, dtype=np.float64)
        square = square + (F.T @ F).astype(np.float64)
    mean = mean / len(samples)
    return mean, square / len(samples) - np.outer(mean, mean)


def samples_with_all_pairs(
    n_sites, particles, pairs, target, seed, n_samples=200000, blocks=160, first_steps=5, ramp=1
):
    """Samples of the model that fixes <ZZ> for every pair of modes, from many short chains.

    The fit starts with `first_steps` Newton steps from few samples. Strong correlations need more of them, and
    the steps diverge if all correlations are demanded at once. The targets of the first `ramp` steps therefore
    contain a growing share of the connected correlations.
    """

    def draw(parameters, n_samples, seed, chains=50):
        n = n_samples // chains
        parts = [sample(n_sites, particles, pairs, parameters, n, seed * 1000 + k, 3, 300) for k in range(chains)]
        return np.concatenate(parts)

    means, last = target[: 2 * n_sites], []
    connected = np.concatenate([np.zeros(2 * n_sites), target[2 * n_sites :] - means[pairs].prod(1)])
    fields = np.arctanh(np.clip(means, -0.98, 0.98))
    parameters = np.concatenate([fields, np.zeros(len(pairs))])
    schedule = (20000,) * first_steps + (50000,) * 4 + (100000,) * 3
    for step, size in enumerate(schedule):
        mean, covariance = moments(draw(parameters, size, 7 + step + seed), pairs)
        covariance[np.diag_indices(len(covariance))] += 1e-4
        goal = target - (1 - min(1.0, (step + 1) / ramp)) * connected
        change = np.linalg.solve(covariance, goal - mean - 1e-4 * parameters)
        parameters = parameters + change * min(1.0, 1 / np.abs(change).max())
        if step >= len(schedule) - 3:
            last.append(parameters)
    return draw(np.mean(last, 0), n_samples, 99 + seed, blocks)


def line(L, values, opposite_spins, penalty, fit_seed, seed, n_samples=200000):
    """Line of the random model with the given <Z> and <ZZ>.

    `values` lists <Z> of all modes and <ZZ> of `constrained_pairs(L, opposite_spins)`.
    Returns the line, the largest and the rms deviation of a constraint.
    """
    N, particles, pairs = L * L, PARTICLES[L], constrained_pairs(L, opposite_spins)
    target = feasible(values, N, particles)
    parameters = fit(N, particles, pairs, target, penalty, fit_seed)
    samples = sample(N, particles, pairs, parameters, n_samples, seed)
    deviation = features(samples, pairs).mean(0) - target
    return LineEstimator(L)(samples), float(np.abs(deviation).max()), float((deviation**2).mean() ** 0.5)
