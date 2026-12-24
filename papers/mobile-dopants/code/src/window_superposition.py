"""Thermal weights of singly occupied open windows in the spin-projected superposition of determinants, for U/t = 11.2 and t'/t = 0.14.

The code of a window has bit k set for spin up at site k = b i + j. One pattern per class under reflections, rotations and the global spin
flip is computed.

usage: window_superposition.py <a> <b> <part> <parts> <exchange|double> <out.npz>     (double: also states with two exchanges)
"""
import sys
import time
from functools import partial

import gaussianx as ng
import jax
import jax.numpy as jnp
import numpy as np
from gaussianx.models import hubbard_subspace as hs
from gaussianx.models import hubbard_thermal as ht

from window_weights import BETAS, window_hopping


def representatives(a, b):
    """The smallest code in the symmetry class of every code."""
    sites = a * b
    codes, grid = np.arange(1 << sites), np.arange(sites).reshape(a, b)
    maps = [grid, grid[::-1], grid[:, ::-1], grid[::-1, ::-1]]
    if a == b:
        maps += [g.T for g in maps]
    best = np.full(1 << sites, 1 << sites)
    for g in maps:
        new = np.zeros(1 << sites, dtype=np.int64)
        for k, s in enumerate(g.ravel()):
            new |= ((codes >> int(s)) & 1) << k
        best = np.minimum(best, np.minimum(new, (1 << sites) - 1 - new))
    return best


@partial(jax.jit, static_argnames=("down", "up"))
def weights(H, occupied, bonds, betas, moves, down, up):
    """log weight of one initial state at every inverse temperature, and the norm of the state in the projected basis."""
    sites = H.hopping.shape[-1]
    stack, active = hs.snapshot_branches(H, occupied, down, up, bonds, 0, 10, 0.05, 0.1, 4, 5, moves)
    use = jnp.concatenate((jnp.ones(11, bool), (active == 1) | (active == 4)))
    spins = tuple(j / 2 for j in range(up - down, sites + 1, 2))
    shifts = (jnp.arange(sites)[:, None] + jnp.arange(sites)[None]) % sites
    m = ht.spin_multiplets(H, stack, shifts, spins=spins, chunk_size=16, active=use)

    def block(gram, h):
        g, v = jnp.linalg.eigh((gram + gram.T.conj()) / 2)
        keep = g > jnp.maximum(1e-10 * g[-1], 1e-13)
        x = v * jnp.where(keep, 1 / jnp.sqrt(jnp.where(keep, g, 1.0)), 0.0)
        e, q = jnp.linalg.eigh(x.T.conj() @ (h + h.T.conj()) / 2 @ x)
        return jnp.abs(q.T.conj() @ (x.T.conj() @ gram[:, 0])) ** 2, e

    p, e = jax.vmap(block)(m.gram, m.hamiltonian)
    low = jnp.min(jnp.where(p > 1e-14, e, jnp.inf))
    return jnp.log(jnp.sum(p * jnp.exp(-betas[:, None, None] * (e - low)), axis=(1, 2))) - betas * low, p.sum()


def main():
    jax.config.update("jax_enable_x64", True)
    a, b, part, parts = (int(c) for c in sys.argv[1:5])
    double, out, start, sites = sys.argv[5] == "double", sys.argv[6], time.time(), a * b
    H = ng.operator.Hubbard(jnp.asarray(window_hopping(a, b, 0.14)), 11.2)
    pairs = [[i, j] for i in range(sites) for j in range(i + 1, sites) if abs(i // b - j // b) + abs(i % b - j % b) == 1]
    near = np.array(pairs, np.int32)
    moves = hs.TwoStepMoves.from_bonds(near) if double else None
    codes = np.unique(representatives(a, b))
    count = np.bitwise_count(codes.astype(np.uint64)).astype(int)
    result, worst = {}, 0.0
    for n in np.unique(count):
        for code in codes[count == n][part::parts]:
            up = (int(code) >> np.arange(sites)) & 1
            up = up if 2 * up.sum() >= sites else 1 - up
            down = 1 - up
            if down.sum() == 0:  # the polarized state is an eigenstate with energy zero
                result[int(code)] = np.zeros(len(BETAS))
                continue
            w, norm = weights(H, jnp.asarray(np.stack([down, up])), jnp.asarray(near), jnp.asarray(BETAS), moves, int(down.sum()), int(up.sum()))
            result[int(code)] = np.asarray(w)
            worst = max(worst, abs(float(norm) - 1))
    np.savez(out, codes=np.array(list(result), dtype=np.int64), logw=np.array(list(result.values())).reshape(-1, len(BETAS)), betas=BETAS, norm=worst)
    print(*sys.argv[1:], len(result), "patterns", f"norm error {worst:.1e}", f"{time.time() - start:.0f} s", flush=True)


if __name__ == "__main__":
    main()
