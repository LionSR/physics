"""Test how the finite step in imaginary time changes the mixture of Gaussian states.

`sample.py` divides the evolution into steps of at most 1/32. For 16 occupation states from short Markov chains, this program repeats
the evolution with steps of 1/32, 1/64 and 1/128 and takes the last one as the reference. It changes the weights of the 16 states
accordingly and prints how much their average correlations move.
"""
import argparse
import sys
from math import ceil
from pathlib import Path

import jax
import jax.numpy as jnp
import numpy as np

from gaussianx.models import hubbard_sampling, hubbard_thermal

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "figure-reproduction"))
from compare import CUTS, L, PARAMETERS
from sample import BONDS, model, proposals


def intervals(T, step):
    """Equal steps that end at half the inverse temperature, and their number."""
    n = ceil(0.5 / (T * step))
    return jnp.full((1, n), 0.5 / (T * n)), jnp.array([n], dtype=jnp.int32)


def typical_states(H, sites, signs, U, T):
    """Occupation states after 256 proposals of 16 chains, with a coarse time step."""
    states, key = hubbard_sampling.initial_occupations(signs, L**2, 16, seed=5), jax.random.key(3)
    for j in range(16):
        states = hubbard_sampling.sample(
            jax.random.fold_in(key, j), H, states, sites, *intervals(T, 1 / 8), burn=0, half=8, moves=24,
            pair_probability=0.25, cluster_probability=0.25, staggered_probability=0.10, **proposals(U, T)).final_state
    return states


def evolved(H, sites, states, T, step):
    """Logarithm of the weight and spin correlations of every state after the evolution."""
    steps, counts = intervals(T, step)

    @jax.jit
    @jax.vmap
    def one(state):
        start = jax.vmap(jnp.diag)(state.astype(H.hopping.dtype))
        (P, log_weight), _ = hubbard_thermal.imaginary_path(H, start, steps, counts=counts, observe=lambda _: ())
        return log_weight, hubbard_thermal.slater_moments(P, sites, higher=False)[: 2 * len(BONDS)]

    return [np.asarray(x) for x in one(states)]


def main():
    for tp in CUTS:
        U, T = PARAMETERS[tp]
        lattice, H, sites = model(L, U, tp)
        states = typical_states(H, sites, lattice.sublattice_signs(), U, T)
        reference_log_weight, reference = evolved(H, sites, states, T, 1 / 128)
        for inverse in (32, 64):
            log_weight, correlations = evolved(H, sites, states, T, 1 / inverse)
            log_ratio = reference_log_weight - log_weight
            weights = np.exp(log_ratio - log_ratio.max())
            change = weights @ reference / weights.sum() - correlations.mean(axis=0)
            print(f"t'/t = {tp}, step 1/{inverse}: the correlations are wrong by at most {abs(change).max():.1e}")


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    with jax.enable_x64():
        main()
