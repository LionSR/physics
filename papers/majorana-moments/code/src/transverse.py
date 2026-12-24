"""Independent reference: contraction of the circuit along the chain, compressed in time.

usage: python code/src/transverse.py <sites> <phase> <rank> <out.npz>

The moments of all Majorana products form a network with one row per site and one column per step.
This program stores the history of each bond, that is everything on one side of the bond, as a
tensor train in time. It sweeps along the chain, adds one site at a time and truncates the new
history against the history of the other side. The truncation acts on correlations in time, not in
space, and shares only the gate matrices and the final projection with moments.py. 60 sites at rank
320 take about one hour on 12 cores. Rounding decides between nearly equal directions, so that two machines agree only within
the truncation error.

In this file a mode has the basis 1, 1 - 2n, gamma_1, gamma_2. Every index carries two bits, the
parities of the numbers of spin-up and spin-down Majorana operators, which are conserved.
"""

import argparse
import ctypes
import time
from functools import lru_cache

import numpy as np
from moments import HOP, STEPS, gates, library, project

DAMP = 0.8  # weight of every index of a history other than the trace
PROBE = 0.35  # weight of the occupations that are carried along
SEED_RANK = 40  # rank of the first sweep, which starts from random vectors
WARM, MEASURED = 2, 3  # warm-up sweeps after the random one, and sweeps with measurements. One sweep between them adds the probes
NOISE, NOISE_RANK = 5e-4, 24  # random vectors added to every environment
BIAS = np.array([0.8, 1.0, 1.0, 1.1])  # weights of the four parities of an environment
DENSITY = 1.3  # weight of the outgoing index 1 - 2n
CUTOFF = 4e-8  # relative singular value


@lru_cache(maxsize=1)
def native():
    lib = library("transverse.cc")
    p, i, f = ctypes.c_void_p, ctypes.c_int, ctypes.c_double
    lib.store.argtypes, lib.store.restype = [i, i, p, p, p, p], i
    lib.restore.argtypes, lib.restore.restype = [i, i, p, p, p, p], None
    lib.multiply.argtypes, lib.multiply.restype = [i, i, i, p, p, p, p, p, p], None
    lib.truncate.argtypes, lib.truncate.restype = [i, i, i, f, p, p, p, p, p], i
    return lib


def address(a):
    assert a.flags.c_contiguous
    return a.ctypes.data


def fuse(x, y):
    """Parities of a pair of indices."""
    return (x[:, None] ^ y).ravel()


def mode(spin):
    """Parities of the four basis elements of a mode."""
    return np.array([0, 0, 1 << int(spin), 1 << int(spin)], np.uint8)


class Packed:
    """One tensor [later bond, port, earlier bond, port] of a history, stored by parity blocks."""

    def __init__(self, x, later, earlier, spin):
        self.later, self.earlier, self.shape = later, earlier, x.shape
        self.rows, self.columns = fuse(later, mode(spin)), fuse(earlier, mode(spin))
        self.data = np.empty(np.bincount(self.columns, minlength=4) @ np.bincount(self.rows, minlength=4), np.float32)
        x = np.ascontiguousarray(x)
        size = native().store(len(self.rows), len(self.columns), address(self.rows), address(self.columns), address(x), address(self.data))
        assert size == len(self.data)

    def array(self):
        x = np.empty(self.shape)
        native().restore(len(self.rows), len(self.columns), address(self.rows), address(self.columns), address(self.data), address(x))
        return x


def multiply(a, b, rows, columns, shared):
    """Matrix product of two matrices that are block diagonal in the parities."""
    if min(a.shape[0], b.shape[1], a.shape[1]) < 80:
        return a @ b
    x = np.empty((len(rows), len(columns)))
    a, b = np.ascontiguousarray(a), np.ascontiguousarray(b)
    native().multiply(len(rows), len(columns), len(shared), *map(address, (rows, columns, shared, a, b, x)))
    return x


def leading(z, rows, columns, rank):
    """Orthonormal basis of the leading left singular vectors, and its parities."""
    q, parity = np.empty(z.shape[0] * rank), np.empty(rank, np.uint8)
    z = np.ascontiguousarray(z)
    n = native().truncate(len(rows), len(columns), rank, CUTOFF, *map(address, (rows, columns, z, q, parity)))
    if n < 0:
        raise ArithmeticError("the diagonalization of the Gram matrix failed")
    return q[: len(z) * n].reshape(len(z), n), parity[:n]


def reorder(gate):
    """From the basis 1, gamma_1, gamma_2, 2n - 1 of moments.py to that of this file."""
    order, sign = np.array([0, 3, 1, 2]), np.array([1.0, -1.0, 1.0, 1.0])
    index, sign = (4 * order[:, None] + order).ravel(), np.kron(sign, sign)
    return gate[index][:, index] * sign[:, None] * sign


SWAP = np.arange(16).reshape(4, 4).T.ravel()


@lru_cache(maxsize=None)
def hop(angle, direction):
    h = reorder(gates(angle, 0.0, 1.0, 1.0)[0])
    return h if direction == 1 else h[np.ix_(SWAP, SWAP)]


@lru_cache(maxsize=None)
def split_hop(angle, spin, direction):
    """Write a hop as a sum over 16 products of maps on its two sites, sorted by parity."""
    w = hop(angle, direction).reshape(4, 4, 4, 4).transpose(0, 2, 1, 3).reshape(16, 16)
    parity = fuse(mode(spin), mode(spin))
    near, far = np.zeros_like(w), np.zeros_like(w)
    for q in np.unique(parity):
        i = np.where(parity == q)[0]
        u, s, v = np.linalg.svd(w[np.ix_(i, i)])
        near[np.ix_(i, i)] = (u * np.sqrt(s)).T
        far[np.ix_(i, i)] = np.sqrt(s)[:, None] * v
    near, far = near.reshape(16, 4, 4), far.reshape(16, 4, 4)
    trace = near[:, 0, :]  # response to the trace of the far site, kept exactly
    norm = np.linalg.norm(trace, axis=0)
    return near, far, trace / norm, norm, parity


def start(site):
    """Moments of the two modes of a site in the Neel state: up on odd sites, down on even sites."""
    empty, full = np.array([1.0, 1.0, 0.0, 0.0]), np.array([1.0, -1.0, 0.0, 0.0])
    return np.outer(*((full, empty) if site % 2 else (empty, full)))


def environments(near, far, swap, initial, kick):
    """Contractions of a site with the histories of both sides, from the start up to every step."""
    out = [initial.reshape(1, 4, 4, 1)]
    for k in range(len(near) - 1):
        a, b = near[k], far[k]
        g = out[-1][: len(a.earlier), :, :, : len(b.earlier)]
        if swap[k]:
            g = g.swapaxes(1, 2)
        x = g.swapaxes(2, 3).reshape(len(a.columns), len(b.columns))
        x = multiply(a.array().reshape(len(a.rows), -1), x, a.rows, b.columns, a.columns)
        x = multiply(x, b.array().reshape(len(b.rows), -1).T, a.rows, b.rows, b.columns)
        x = x.reshape(len(a.later), 4, len(b.later), 4)
        if swap[k]:
            x = x.swapaxes(1, 3)
        x = x.transpose(1, 3, 0, 2).reshape(16, -1)
        out.append((kick @ x).reshape(4, 4, len(a.later), len(b.later)).transpose(2, 0, 1, 3).copy())
    return out


def half_hops(direction):
    """The last half hop of a step in front of 1 - 2n on either site, and the weights of a port."""
    h = hop(HOP, direction).reshape(4, 4, 4, 4)
    return np.stack([h[1, 0], h[0, 1]]), np.array([1.0, DAMP, DAMP, DAMP])


def probes(position, half, port, mean):
    """Registers that carry 1 - 2n of all modes passed so far, minus its mean for the new modes."""
    old = 2 * position - 1 if position else 0
    bond = 4 if position else 1
    w = np.zeros((2 * position + 1, bond + old, 4))
    if position:
        w[np.arange(old), bond + np.arange(old), 0] = 1.0
        w[old:, :4, :] = PROBE * half / port[None, :, None]
    else:
        w[0, 0, 1] = PROBE
    w[old:, 0, 0] -= PROBE * mean
    return w


def add_site(near, far, swap, initial, kick, rank, environment, position, record, seed, extra, direction):
    """History of the next bond: multiply by one site, from the last step to the first, and truncate."""
    first_sweep = environment is None
    damp = 1.0 if first_sweep else DAMP
    out = [None] * len(near)
    later = np.zeros(1, np.uint8)
    carry = np.zeros((1, 1, 4, 4))
    carry[0, 0, 0, 0] = 1.0
    half, port = half_hops(direction)
    rng = np.random.default_rng(seed)
    for k in range(len(near) - 1, -1, -1):
        a, spin = near[k], 1 - int(swap[k])
        g, h, trace, norm, virtual = split_hop(2 * HOP if k else HOP, spin, direction)
        leg = mode(spin)
        outer, rows = fuse(later, leg), fuse(later, virtual)

        x = (carry.reshape(-1, 16) @ kick).reshape(*carry.shape)
        if swap[k]:
            x = x.swapaxes(2, 3)
        x = x.transpose(0, 3, 1, 2).reshape(len(carry) * 4, -1)
        x = multiply(x, a.array().reshape(len(a.rows), -1), outer, a.columns, a.rows)

        def forward(e, parity):
            z = multiply(x, e.reshape(x.shape[1], -1), outer, fuse(leg, parity), a.columns).reshape(len(carry), 16, -1)
            return (g.reshape(16, 16) @ z).reshape(len(carry) * 16, -1)

        def backward(q, parity):
            z = (g.reshape(16, 16).T @ q.reshape(len(carry), 16, -1)).reshape(len(carry) * 4, -1)
            v = multiply(z.T, x, fuse(leg, parity), a.columns, outer)
            return v.reshape(4, q.shape[1], -1, 4).transpose(1, 2, 3, 0)

        if k == 0:
            one = np.zeros(1, np.uint8)
            z = forward((initial.T if swap[k] else initial).reshape(1, 4, 4, 1), one)
            out[k] = Packed(expose(z, h), later, one, spin)
            break
        if first_sweep or extra:  # random vectors, for a new history or to enlarge the old one
            count = rank + 12 if first_sweep else extra
            parity = np.arange(count, dtype=np.uint8) % 4
            columns = fuse(a.columns, leg)
            sketch = forward(rng.standard_normal((len(columns), count)) * (columns[:, None] == parity), parity)
        if first_sweep:
            sketch /= np.maximum(np.linalg.norm(sketch, axis=0), 1e-14)
            z, parities = forward(backward(sketch, parity).transpose(1, 2, 3, 0), parity), parity
        else:
            e = environment[k].swapaxes(1, 2) if swap[k] else environment[k]
            z, parities = forward(e[: len(a.earlier)], far[k - 1].later), far[k - 1].later
            if extra:
                z = np.hstack([z, sketch * (NOISE * np.linalg.norm(z) / max(np.linalg.norm(sketch), 1e-12))])
                parities = np.r_[parities, parity]
            z *= (BIAS if spin == 0 else BIAS[[0, 2, 1, 3]])[parities]
        dense = not first_sweep and len(z) >= 64
        if dense:
            z[16:64] *= DENSITY
        u, kept = leading(z[16:], rows[16:], parities, rank - 4)
        q = np.zeros((len(z), len(kept) + 4))
        q[16:, 4:] = u
        q[:16, :4] = trace
        earlier = np.r_[leg, kept]
        if dense:
            q[16:64] *= DENSITY
        v = backward(q, earlier)
        if dense:
            q[16:64] /= DENSITY**2
        v[:4] = 0.0
        v[:4, 0, 0, :] = np.eye(4)
        v[1:] *= damp
        q[:, :4] *= norm
        q[:, 1:] /= damp
        out[k] = Packed(expose(q, h), later, earlier, spin)
        if record:
            mean = half.reshape(2, -1) @ (e[:4, :, 0, 0] / port[:, None]).ravel() if position else np.array([e[0, 1, 0, 0]])
            w = probes(position, half, port, mean)
            carry = np.zeros((len(v) + len(w), len(e), 4, 4))
            carry[: len(v), : v.shape[1]] = v
            bond = 4 if position else 1
            carry[len(v) :, :bond, :, 0] = w[:, :bond]
            if position:
                carry[len(v) :, len(a.earlier) :, :, 0] = w[:, 4:]
            later = np.r_[earlier, np.zeros(len(w), np.uint8)]
        else:
            carry, later = v, earlier
        if swap[k]:
            carry = carry.swapaxes(2, 3)
    return out


def expose(q, h):
    a = q.shape[0] // 16
    return (h.reshape(16, 16).T @ q.reshape(a, 16, -1)).reshape(a, 4, 4, -1).transpose(0, 1, 3, 2).copy()


def read(g, site, step, sites, half, mirrored, port):
    """Means and covariances of 1 - 2n of all modes, from the environment of one site after one step."""
    left_sites, right_sites = site, sites - 1 - site
    if (step + site - 1) % 2:
        g = g.swapaxes(1, 2)

    def side(count, size, h):
        if not count:
            return np.array([[[0.0, 1.0, 0.0, 0.0]]])
        x = np.zeros((2, size, 4))
        x[:, :4] = h / port[None, :, None]
        return x

    left = side(left_sites, g.shape[0], half)
    right = side(right_sites, g.shape[-1], mirrored[::-1])
    old_l, old_r = (2 * n - 1 if n else 0 for n in (left_sites, right_sites))
    u = np.zeros((2 * left_sites + 1, len(g), 4))
    v = np.zeros((2 * right_sites + 1, g.shape[-1], 4))
    u[old_l:] = left
    v[: len(right)] = right
    u[np.arange(old_l), np.arange(old_l) - old_l, 0] = 1 / PROBE
    v[len(v) - 1 - np.arange(old_r), np.arange(old_r) - old_r, 0] = 1 / PROBE
    u, v = u.reshape(len(u), -1), v.reshape(len(v), -1)
    mean_l, mean_r = u @ g[:, :, 0, 0].ravel(), v @ g[0, 0].T.ravel()
    joint = (u @ g.reshape(4 * len(g), -1)).reshape(len(u), 4, -1).swapaxes(1, 2).reshape(len(u), -1) @ v.T
    z = np.r_[mean_l[old_l:], mean_r[: len(right)]]
    bond = g[1, 1, 0, 0] / port[1] if left_sites else None  # the two modes joined by the last hop on the left
    return z, bond, joint, joint - np.outer(mean_l, mean_r)


def sample(environment, site, sites, z, c, direction):
    (half, port), (mirrored, _) = half_hops(direction), half_hops(-direction)
    n = 2 * site + 1
    old = 2 * site - 1 if site else 0
    new = 2 if site != sites - 1 else 1
    for k in range(1, STEPS + 1):
        mean, bond, _, cov = read(environment[k], site, k, sites, half, mirrored, port)
        z[k - 1, old:n] = mean[: n - old]
        if site == sites - 1:
            z[k - 1, -1] = mean[-1]
        if site:
            c[k - 1, n - 2, n - 1] = bond - mean[0] * mean[1]
        c[k - 1, old:n, n : n + new] = cov[old:, :new]
        if n > 1:  # distant pairs are read at the site in the middle between them
            p, q = (np.arange(n) + 1) // 2, (np.arange(cov.shape[1]) + n + 1) // 2
            middle = ((p[:, None] + q) // 2 == site) & (q > p[:, None] + 1)
            c[k - 1, :n, n:][middle] = cov[middle]


def assemble(z, c, sites):
    """Tables of <n_p n_q>, averaged with their image under reflection and particle-hole exchange."""
    modes = np.arange(2 * sites)
    first = (modes // 2 + modes % 2) % 2
    mirror = modes.reshape(-1, 2)[::-1].ravel()
    out = [np.outer(first, first)]
    for k in range(1, STEPS + 1):
        s = [(k + cut - 1) % 2 for cut in range(sites + 1)]
        label = np.concatenate([2 * np.arange(max(0, cut - 1), min(sites, cut + 1)) + s[cut] for cut in range(sites + 1)])
        order = np.argsort(label)
        mean, cov = z[k - 1, order], (c[k - 1] + c[k - 1].T)[np.ix_(order, order)]
        mean, cov = (mean - mean[mirror]) / 2, (cov + cov[np.ix_(mirror, mirror)]) / 2
        n = (1 - mean) / 2
        y = np.outer(n, n) + cov / 4
        np.fill_diagonal(y, n)
        out.append(y)
    return np.stack(out)


def transverse(sites, phase, rank, verbose=False):
    """Raw tables after 0, 1, ..., 30 steps."""
    begin = time.perf_counter()
    kick = reorder(gates(0.0, phase, 1.0, 1.0)[2][SWAP])
    zero = np.zeros(1, np.uint8)
    history = [None] * (sites + 1)
    for i in (0, sites):
        history[i] = [Packed(np.eye(4).reshape(1, 4, 1, 4), zero, zero, (i + k - 1) % 2) for k in range(STEPS + 1)]
    last = WARM + 1 + MEASURED
    for sweep in range(last + 1):
        direction = -1 if (last - sweep) % 2 else 1
        z, c = np.zeros((STEPS, 2 * sites)), np.zeros((STEPS, 2 * sites, 2 * sites))
        for position, site in enumerate(range(sites) if direction == 1 else range(sites - 1, -1, -1)):
            swap = (np.arange(STEPS + 1) + site - (direction == 1)) % 2
            i = site + (direction == -1)
            j = i + direction
            environment = environments(history[i], history[j], swap, start(site), kick) if sweep else None
            if sweep > WARM + 1:
                sample(environment, position, sites, z, c, direction)
            if position != sites - 1:
                history[j] = add_site(
                    history[i], history[j], swap, start(site), kick, rank if sweep else min(rank, SEED_RANK), environment,
                    position, sweep > WARM, site + sweep * sites, rank if sweep == 1 else NOISE_RANK, direction,
                )  # fmt: skip
        if verbose:
            print(f"sweep {sweep} of {last}: {time.perf_counter() - begin:.0f} s", flush=True)
    return assemble(z, c, sites)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("sites", type=int)
    parser.add_argument("phase", type=float)
    parser.add_argument("rank", type=int)
    parser.add_argument("output")
    args = parser.parse_args()
    raw = transverse(args.sites, args.phase, args.rank, verbose=True)
    np.savez(args.output, raw=raw, projected=project(raw))
