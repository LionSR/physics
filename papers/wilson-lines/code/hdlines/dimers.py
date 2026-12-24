"""Exact samples at U = 0 for initial states made of dimers, unpaired spins and holes."""

import subprocess
import tempfile
from pathlib import Path

import numpy as np

from .circuit import singlet_orbitals
from .lattice import averages, unpack
from .paths import BUILD


def sample(
    propagator,
    first,
    second,
    up,
    down,
    neighbours,
    *,
    triplet=False,
    threads=4,
    chains=16,
    burn_in=400,
    keep=400,
    stride=10,
    seed=1,
    two_at_once=0.0,
):
    """Occupation numbers with probability |<x|psi(t)>|^2, as an array (chains, samples, 2, sites).

    `propagator[i, j]` takes initial orbital j to site i. `first` and `second` are the
    sites of the dimers, `up` and `down` the sites of unpaired spins (-1 if absent).
    A doublon is an unpaired up and an unpaired down spin on the same site.
    `chains` counts the independent Markov chains of each thread. The first threads
    give the same chains for any number of threads. The environment variable MAX_THREADS
    limits how many run at the same time and does not change the samples.
    `two_at_once` is the share of the steps that move two particles. The other steps move one
    particle or exchange two opposite spins. They do not reach all configurations if the
    number of particles in a row can change only when two particles move at once, see
    regenerate/clusters.py.
    """
    n_sites = len(propagator)
    header = np.array([n_sites, len(first), up, down, triplet], np.int32)
    integers = [np.asarray(a, np.int32) for a in (first, second, neighbours)]
    with tempfile.TemporaryDirectory() as folder:
        source, target = Path(folder, "input"), Path(folder, "output")
        source.write_bytes(b"".join(a.tobytes() for a in (header, *integers, propagator.astype(np.complex128))))
        settings = (threads, chains, burn_in, keep, stride, seed, two_at_once)
        subprocess.run([BUILD / "dimer_sampler", source, target, *map(str, settings)], check=True, capture_output=True)
        masks = np.fromfile(target, np.uint64)
    return unpack(masks.reshape(threads * chains, keep, 2), n_sites)


def exact_averages(propagator, first, second, up, down, pairs, *, triplet=False):
    """Exact <Z> of all modes and <ZZ> of `pairs`, for the states of `sample`. Modes 0..N-1 are the up spins."""
    U, N = np.asarray(propagator, complex), len(propagator)
    first, second = np.asarray(first), np.asarray(second)
    P, partner = abs(U) ** 2, np.full(N, -1)
    partner[first], partner[second] = second, first
    density, equal = [], []
    for orbital in (up, down):
        n = np.where(partner >= 0, 0.5, 0.0)
        if orbital >= 0:
            n[orbital] = 1
        both = np.outer(n, n)  # <n_a n_b> in the initial state, where a dimer holds one electron of each spin
        both[first, second] = both[second, first] = 0
        np.fill_diagonal(both, n)
        exchange = np.einsum("ia,ja->ija", U.conj(), U)
        density.append(P @ n)
        equal.append(P @ both @ P.T + np.einsum("ija,ab,jib->ij", exchange, n[:, None] - both, exchange).real)
    a, b = P[:, first], P[:, second]
    flip = U[:, first].conj() * U[:, second]
    opposite = np.outer(*density) - (a - b) @ (a - b).T / 4 + (-1 if triplet else 1) * (flip @ flip.conj().T).real
    n = np.concatenate(density)
    zz = 1 - 2 * n[:, None] - 2 * n + 4 * np.block([[equal[0], opposite], [opposite.T, equal[1]]])
    i, j = np.asarray(pairs).T
    return np.concatenate([1 - 2 * n, zz[i, j]])


def deviation(chains, exact, pairs):
    """Rms deviation of sampled <Z> and <ZZ> from the values of `exact_averages`, in standard errors."""
    mean, error = mean_and_error([averages(chain, pairs) for chain in chains])
    return float(np.sqrt(np.mean(((mean - exact) / error) ** 2)))


def open_lattice_neighbours(Lx, Ly=None):
    """Four neighbours of every site; the site itself where a neighbour is missing."""
    Ly = Ly or Lx

    def number(x, y, x0, y0):
        return x * Ly + y if 0 <= x < Lx and 0 <= y < Ly else x0 * Ly + y0

    return np.array(
        [
            [number(x + dx, y + dy, x, y) for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1))]
            for x in range(Lx)
            for y in range(Ly)
        ]
    )


def sample_singlet_state(L, propagator, **settings):
    """Samples of the experiment's state with two holes on the open L x L lattice, L = 5 or 6."""
    first, second, up, down = singlet_orbitals(L)
    return sample(propagator, first, second, up, down, open_lattice_neighbours(L), **settings)


def mean_and_error(chain_values):
    """Average over chains and its error from the scatter between independent chains."""
    chain_values = np.asarray(chain_values)
    return chain_values.mean(0), chain_values.std(0, ddof=1) / len(chain_values) ** 0.5
