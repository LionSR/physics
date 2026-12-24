"""The circuit of the experiment on short open chains, free fermions, and local windows.

usage: python code/src/circuit.py exact <sites> <phase> <out.npy>
       python code/src/circuit.py symmetry

A step consists of a hopping layer, the interaction exp(-i phase sum_j n_{j,up} n_{j,down}) and the
other hopping layer. In layer A, spin up hops on the bonds (j, j+1) with even j and spin down on
those with odd j; layer B is the reverse. Odd steps are A, interaction, B and even steps are
B, interaction, A. Modes are ordered up, down at site 0, up, down at site 1, and so on. Entry
[t, p, q] of a table is <n_p n_q> after t steps, with the occupations <n_p> on the diagonal.
"""

import sys

import numpy as np
from scipy.linalg import expm

STEPS, HOP = 30, 0.2  # number of steps, J dt


def neel(sites):
    """Occupied sites of the initial state: up on odd sites, down on even sites."""
    return tuple(range(1, sites, 2)), tuple(range(0, sites, 2))


def hopping(sites, first, angle):
    """One-body unitary of exp[i angle (c_j^+ c_{j+1} + h.c.)] on the bonds j = first, first + 2, ..."""
    h = np.zeros((sites, sites))
    j = np.arange(first, sites - 1, 2)
    h[j, j + 1] = h[j + 1, j] = np.broadcast_to(angle, sites)[j]
    return expm(1j * h)


def mirrored(t, k, s):
    """Parity of the bonds on which spin s (0: up) hops in layer k of step t, all counted from 0."""
    return (t + k + s) % 2


def evolve(sites, phases, angles=HOP, occupied=None, bonds=mirrored):
    """State vectors after every step.

    `phases` holds one phase per step or an array [step, site]. `angles` is a number or an array
    [step, layer, spin, bond]. `bonds` can replace the order of the layers.
    """
    import ffsim

    occupied = occupied or neel(sites)
    number = tuple(len(o) for o in occupied)
    angles = np.broadcast_to(angles, (len(phases), 2, 2, sites))
    state = ffsim.slater_determinant(sites, occupied)
    yield state
    for t, phase in enumerate(phases):
        first, second = ([hopping(sites, bonds(t, k, s), angles[t, k, s]) for s in (0, 1)] for k in (0, 1))
        state = ffsim.apply_orbital_rotation(state, tuple(first), sites, number)
        state = ffsim.apply_diag_coulomb_evolution(state, (None, np.diag(np.broadcast_to(phase, sites)), None), 1.0, sites, number)
        state = ffsim.apply_orbital_rotation(state, tuple(second), sites, number)
        yield state


def table(state, sites, occupied=None):
    """All <n_p n_q> from the probabilities of the occupation strings."""
    from pyscf.fci import cistring

    strings = (cistring.make_strings(range(sites), len(o)) for o in occupied or neel(sites))
    up, down = ((s[:, None] >> np.arange(sites) & 1).astype(float) for s in strings)
    p = np.abs(state.reshape(len(up), len(down))) ** 2
    p /= p.sum()
    out = np.zeros((2 * sites, 2 * sites))
    out[0::2, 0::2] = up.T @ (p.sum(1)[:, None] * up)
    out[1::2, 1::2] = down.T @ (p.sum(0)[:, None] * down)
    out[0::2, 1::2] = up.T @ p @ down
    out[1::2, 0::2] = out[0::2, 1::2].T
    return out


def exact(sites, phase, steps=STEPS):
    """Tables after 0, 1, ..., steps steps. 16 sites take a few minutes on a large node."""
    return np.array([table(s, sites) for s in evolve(sites, [phase] * steps)])


def determinants(sites, steps):
    """Probabilities of all outcomes at phase 0 or pi, from one determinant for each spin."""
    from pyscf.fci import cistring

    layers = [hopping(sites, k, HOP) for k in (0, 1)]
    out = []
    for s, occupied in enumerate(neel(sites)):
        v = np.eye(sites)
        for t in range(steps):
            v = layers[mirrored(t, 1, s)] @ layers[mirrored(t, 0, s)] @ v
        outcomes = ([j for j in range(sites) if x >> j & 1] for x in cistring.make_strings(range(sites), len(occupied)))
        out.append([abs(np.linalg.det(v[np.ix_(x, occupied)])) ** 2 for x in outcomes])
    return np.outer(*out).ravel()


def pairs(n, covariance):
    """<n_p n_q> from the occupations and covariances, with <n_p> on the diagonal."""
    out = covariance + n[:, :, None] * n[:, None, :]
    i = np.arange(n.shape[1])
    out[:, i, i] = n
    return out


def free(sites, steps=STEPS):
    """The tables at phase 0, and therefore also at phase pi, for any number of sites."""
    n = np.zeros((steps + 1, 2 * sites))
    c = np.zeros((steps + 1, 2 * sites, 2 * sites))
    layers = [hopping(sites, k, HOP) for k in (0, 1)]
    for s, occupied in enumerate(neel(sites)):
        orbitals = np.eye(sites, dtype=complex)[:, list(occupied)]
        for t in range(steps + 1):
            if t:
                first, second = (mirrored(t - 1, k, s) for k in (0, 1))
                orbitals = layers[second] @ (layers[first] @ orbitals)
            g = orbitals @ orbitals.conj().T
            n[t, s::2] = g.diagonal().real
            c[t, s::2, s::2] = -np.abs(g) ** 2
    return pairs(n, c)


def windows(sites, width, simulate):
    """Coherent cores of arXiv:2612.29058: all windows of `width` sites minus their overlaps.

    `simulate(w)` returns the tables of an isolated chain of w sites that starts with spin down. In
    a window that starts at an odd site the two spins exchange their roles.
    """
    n, c = 0, 0
    for w, sign in ((width, 1), (width - 1, -1)):
        local = simulate(w)
        if np.ndim(n) == 0:
            n = np.zeros((len(local), 2 * sites))
            c = np.zeros((len(local), 2 * sites, 2 * sites))
        occupation = np.einsum("tii->ti", local)
        covariance = local - occupation[:, :, None] * occupation[:, None, :]
        exchange = np.arange(2 * w).reshape(-1, 2)[:, ::-1].ravel()
        for start in range(sites - w + 1) if sign > 0 else range(1, sites - w):
            order = exchange if start % 2 else np.arange(2 * w)
            span = slice(2 * start, 2 * (start + w))
            n[:, span] += sign * occupation[:, order]
            c[:, span, span] += sign * covariance[:, order][:, :, order]
    return pairs(n, c)


def rmse(x, y):
    """Root-mean-square differences of the occupations and of the distinct pairs, without step 0."""
    d = (x - y)[1:]
    i, j = np.triu_indices(d.shape[-1], 1)
    return np.sqrt((np.einsum("tii->ti", d) ** 2).mean()), np.sqrt((d[:, i, j] ** 2).mean())


def symmetry():
    """Test the theorem, free fermions at phase pi, the first step, and that other orders lose the period."""
    rng = np.random.default_rng(7)
    steps = 12
    for sites in (5, 6, 7, 8, 9):
        worst, control = 0.0, 0.0
        for _ in range(4):
            occupied = tuple(tuple(map(int, np.sort(rng.choice(sites, rng.integers(1, sites), replace=False)))) for _ in (0, 1))
            angles = rng.uniform(0, np.pi, (steps, 2, 2, sites))
            phases = rng.uniform(0, 2 * np.pi, (steps, sites))
            states = [np.array(list(evolve(sites, phases + d, angles, occupied))) for d in (0, np.pi, 1)]
            assert np.minimum(abs(states[0] - states[1]), abs(states[0] + states[1])).max() < 1e-13  # a sign for each configuration
            p, q, r = (np.abs(s) ** 2 for s in states)
            worst, control = max(worst, np.abs(p - q).max()), max(control, np.abs(p - r).max())
        assert worst < 1e-14 < control
        print(f"{sites} sites, {steps} steps, random hops, phases and strings: phase + pi changes the probabilities by {worst:.0e}, phase + 1 by {control:.2f}")
    for sites in (6, 8, 10):
        p = {x: np.abs(list(evolve(sites, [x] * STEPS))) ** 2 for x in (0, 0.4, -0.4, np.pi - 0.4, np.pi, 1.0)}
        for a, b in ((0.4, -0.4), (0.4, np.pi - 0.4), (0, np.pi)):
            assert np.abs(p[a] - p[b]).max() < 1e-14
        assert np.abs(p[0.4] - p[1.0]).max() > 0.1
        assert np.abs(p[0.4][1] - p[1.0][1]).max() < 1e-14 < np.abs(p[0.4][2] - p[1.0][2]).max()
        assert np.abs(p[np.pi][STEPS] - determinants(sites, STEPS)).max() < 1e-14
        assert max(rmse(exact(sites, np.pi), free(sites))) < 1e-14
    print("Neel state, 30 steps: same outcomes at phase, -phase and pi - phase; free fermions at pi")
    for sites in (4, 6, 8, 10, 12):
        state = list(evolve(sites, [0.4]))[1]
        ups = int(round(np.sqrt(state.size)))
        s = np.linalg.svd(state.reshape(ups, -1), compute_uv=False)
        rank = int((s > 1e-13 * s[0]).sum())
        assert rank == 2 ** (sites // 2 - 1)
        print(f"{sites} sites, first step: Schmidt rank between the two spins {rank}")
    orders = {"A, K, B in every step": lambda t, k, s: (k + s) % 2, "both spins on the same bonds": lambda t, k, s: (t + k) % 2}
    for name, bonds in orders.items():
        change = 0.0
        for x in (0, 0.2, 0.4, 0.8, 1.2):
            p, q = (np.abs(list(evolve(6, [y] * 9, bonds=bonds))) ** 2 for y in (x, x + np.pi))
            change = max(change, np.abs(p - q).max())
        assert change > 0.3
        print(f"{name}: phase + pi changes the probabilities by {change:.2f}")


if __name__ == "__main__":
    if sys.argv[1:] == ["symmetry"]:
        symmetry()
    elif len(sys.argv) == 5 and sys.argv[1] == "exact":
        np.save(sys.argv[4], exact(int(sys.argv[2]), float(sys.argv[3])))
    else:
        sys.exit(__doc__)
