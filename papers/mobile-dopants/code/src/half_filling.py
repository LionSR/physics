"""Spin-projected superposition of determinants at half filling, U/t = 11.2 and t'/t = 0.14, on an L x L torus.

Every initial Fock state x evolves in imaginary time within the Slater determinants. The variational state is the superposition of ten
snapshots of this path and, in the second version, of all determinants that differ from x by one exchange of neighbouring opposite spins
(Eq. (14) of arXiv:2611.19313), projected on total spin. Its thermal weight w(x) and its correlations are computed for initial states drawn
from a classical guide exp(theta . f(x)) and reweighted by w / guide (collect.py). The guide does not bias the averages.

usage: half_filling.py <L> <number of initial states> <seed> <out.npz> [guide.npz]
       half_filling.py fit <guide.npz to write> <raw outputs> ...          fits the guide of the next round
"""
import sys
import time
from functools import partial

import gaussianx as ng
import jax
import jax.numpy as jnp
import numpy as np
from gaussianx.models import hubbard_subspace as hs

U, TPRIME = 11.2, 0.14
BETAS = np.array([0.0, 2.0, 2.5, 3.0, 3.5, 4.0])
START = np.array([-0.35, 0.0, 0.0, -9.0, 5.5, 2.0, 0.0])
DISPLACEMENTS = ((1, 0), (1, 1), (2, 0), (0, 0))


def model(size):
    lattice = ng.lattice.PeriodicLattice.square(size, size)
    hop = lambda ds, t: sum(np.asarray(lattice.displaced_hopping(d, t)) for d in ds)
    H = ng.operator.Hubbard(jnp.asarray(hop(((1, 0), (0, 1)), 1.0) + hop(((1, 1), (1, -1)), TPRIME)), U)
    shells = [(hop(ds, 1.0) != 0).astype(float) for ds in (((1, 0), (0, 1)), ((1, 1), (1, -1)), ((2, 0), (0, 2)))]
    return lattice, H, shells


def features(x, shells, signs):
    """Bond sums of the spins, doublons, doublon-hole pairs by distance and the staggered moment, for a batch (B, 2, sites)."""
    down, up = x[:, 0].astype(float), x[:, 1].astype(float)
    m, d, h = up - down, up * down, (1 - up) * (1 - down)
    spins = [np.einsum("bi,ij,bj->b", m, A, m, optimize=True) / 2 for A in shells]
    pairs = [np.einsum("bi,ij,bj->b", d, A, h, optimize=True) for A in shells[:2]]
    return np.stack([*spins, d.sum(1), *pairs, (m @ signs) ** 2 / m.shape[1]], axis=1)


def draw(theta, count, shells, signs, seed, sweeps=150):
    """Independent Metropolis chains of the guide. A move swaps the states of two sites or moves one particle between them."""
    sites = len(signs)
    rng = np.random.default_rng(seed)
    x = np.zeros((count, 2, sites), int)
    x[:, 1] = rng.random((count, sites)).argsort(1).argsort(1) < sites // 2
    x[:, 0] = 1 - x[:, 1]
    near = np.array([np.flatnonzero(shells[0][i]) for i in range(sites)])
    value, rows = features(x, shells, signs) @ theta, np.arange(count)
    for _ in range(sweeps * sites):
        i = rng.integers(sites, size=count)
        j = np.where(rng.random(count) < 0.5, near[i, rng.integers(near.shape[1], size=count)], rng.integers(sites, size=count))
        y, both, species = x.copy(), rng.random(count) < 0.6, rng.integers(2, size=count)
        for k in (0, 1):
            use = (both | (species == k)) & (i != j)
            a, b = x[rows, k, i], x[rows, k, j]
            y[rows, k, i] = np.where(use, b, a)
            y[rows[i != j], k, j[i != j]] = np.where(use, a, b)[i != j]
        new = features(y, shells, signs) @ theta
        accept = np.log(rng.random(count)) < new - value
        x[accept], value[accept] = y[accept], new[accept]
    return x


@partial(jax.jit, static_argnames=("sites",))
def evaluate(H, occupied, translations, bonds, sites):
    grids = (hs.SnapshotGrid(0, 10), hs.SnapshotGrid(0, 10, exchange=True))
    tr, _, error = hs.transition_term(H, occupied, translations, jnp.asarray(BETAS), down=sites // 2, up=sites // 2, exchange_bonds=bonds,
                                      grids=grids, chunk_size=16)
    return tr.log_z, tr.moments, error


def run(size, count, seed, theta):
    lattice, H, shells = model(size)
    signs = np.asarray(lattice.sublattice_signs()).astype(float)
    x = draw(np.asarray(theta), count, shells, signs, seed)
    translations = jnp.asarray(ng.lattice.translation_perms(lattice))
    bonds = jnp.asarray(np.argwhere(np.triu(shells[0], 1)).astype(np.int32))
    out = [evaluate(H, jnp.asarray(occupied), translations, bonds, lattice.n_sites) for occupied in x]
    moments = np.array([np.asarray(m) for _, m, _ in out])  # [initial state, version, beta, value]
    images = lambda d: np.unique([lattice.translate(v)[0] for v in {(a * p, b * q) for p, q in (d, d[::-1]) for a in (1, -1) for b in (1, -1)}])
    obs = [moments[..., images(d)].mean(-1) for d in DISPLACEMENTS] + [moments[..., lattice.n_sites] / lattice.n_sites]
    return dict(x=x.astype(np.int8), features=features(x, shells, signs), theta=np.asarray(theta), log_w=np.array([np.asarray(w) for w, _, _ in out]),
                obs=np.stack(obs, axis=-1), betas=BETAS, casimir=max(float(e) for _, _, e in out))


def fit(path, files):
    """Weighted least squares of the log weight at the lowest temperature, with emphasis on the likely states."""
    d = [np.load(f) for f in files]
    log_w, f = np.concatenate([x["log_w"] for x in d])[:, 1, -1], np.concatenate([x["features"] for x in d])
    theta = d[0]["theta"]
    r = log_w - f @ theta
    for soft in (1.0, 0.5):  # the milder weights of the second pass are used
        w = np.exp(soft * (r - r.max()))
        q = np.sqrt(w / w.mean())
        A = np.column_stack([np.ones(len(r)), f])
        ridge = np.diag(np.sqrt(np.r_[0, 0.02 * np.ones(f.shape[1])] * len(r)))
        c, *_ = np.linalg.lstsq(np.vstack([q[:, None] * A, ridge]), np.r_[q * log_w, ridge @ np.r_[0, theta]], rcond=None)
    np.savez(path, theta=c[1:])
    print("guide", np.round(c[1:], 3))


if __name__ == "__main__":
    jax.config.update("jax_enable_x64", True)
    if sys.argv[1] == "fit":
        fit(sys.argv[2], sys.argv[3:])
    else:
        size, count, seed, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
        start = time.time()
        np.savez(out, **run(size, count, seed, np.load(sys.argv[5])["theta"] if len(sys.argv) > 5 else START))
        print(out, f"{time.time() - start:.0f} s", flush=True)
