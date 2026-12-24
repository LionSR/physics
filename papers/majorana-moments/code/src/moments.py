"""All occupations and pair occupations of the circuit from compressed Majorana moments.

usage: python code/src/moments.py <sites> <phase> <rank> <out.npz>

Modes are ordered up, down at site 0, up, down at site 1, and so on. Entry [t, p, q] of the result
is <n_p n_q> after t steps, with the occupations <n_p> on the diagonal. `raw` is the output of the
contraction and `projected` the result after `project`. The number of sites must be even.
"""

import argparse
import ctypes
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np
import scipy

STEPS, HOP = 30, 0.2  # number of steps, J dt
# Weights of the truncation, chosen on 16 sites at phase -0.4 and the same in all runs: per Majorana
# operator, for both operators of one mode, per mode of distance, for an odd number in either spin.
WEIGHT, DENSITY, DISTANCE, ODD = 0.35, 2.0, 0.4, 3.0


def library(name):
    """Compile a kernel with the BLAS library inside SciPy, or that of the system."""
    source = Path(__file__).with_name(name)
    blas = next((Path(scipy.__file__).resolve().parents[1] / "scipy.libs").glob("libscipy_openblas-*.so"), None)
    link = ["-DUSE_SCIPY", str(blas), f"-Wl,-rpath,{blas.parent}"] if blas else ["-llapack", "-lblas"]
    with tempfile.TemporaryDirectory() as folder:
        out = f"{folder}/kernel.so"
        subprocess.run(["g++", "-std=c++17", "-O3", "-march=native", "-fPIC", "-shared", str(source), *link, "-o", out], check=True)
        return ctypes.CDLL(out)


def gates(angle, phase, weight, density):
    """Hop, double hop and interaction on two modes, in the weighted basis of Majorana products.

    Index 4a + b: element a on the first mode and b on the second, with 0: identity, 1, 2: the two
    Majorana operators, 3: i times their product, 2n - 1. The interaction also exchanges the modes.
    """
    masks = [[k for k in range(4) if (a + 4 * b) >> k & 1] for a in range(4) for b in range(4)]

    def hop(t):  # minors of the rotation of the four Majorana operators
        c, s = np.cos(t), np.sin(t)
        r = np.kron(np.array([[c, -s], [s, c]]), np.eye(2))
        return np.array([[np.linalg.det(r[np.ix_(i, j)]) if len(i) == len(j) else 0.0 for j in masks] for i in masks])

    # An odd set of the four Majorana operators of a site mixes with its complement.
    kick = np.zeros((16, 16))
    c, s = np.cos(phase / 2), np.sin(phase / 2)
    for i, mask in enumerate(masks):
        a, b = divmod(i, 4)
        swap = 4 * b + a
        if len(mask) % 2 == 0:
            kick[swap, i] = (-1) ** (a.bit_count() * b.bit_count())
        else:
            kick[swap, i] = c
            kick[swap, 15 - i] = (-1) ** (1 + sum(3 - k for k in mask) + (len(mask) - 1) // 2) * s
    d = np.array([1.0, weight, weight, weight**2 * density])
    d = np.kron(d, d)
    return np.stack([hop(angle), hop(2 * angle), kick]) * d[:, None] / d


def ranks(rank):
    """Rank in both sweeps of every step. Early steps get more, since their errors enter all others."""
    k = np.arange(STEPS)
    factor = np.where(k < 10, 1.30, np.where(k < 20, 1.10, np.where(k < 26, 0.85, 0.58)))
    return np.repeat(np.rint(factor * rank), 2).astype(np.int32)


def project(nn):
    """Impose the conserved particle numbers and the symmetry of the circuit on the tables.

    The occupations are averaged with their image under reflection and particle-hole exchange. The
    pair occupations are replaced by the closest ones whose sums over one mode follow from fixed
    particle numbers, then averaged in the same way.
    """
    modes = nn.shape[-1]
    sites, number = modes // 2, modes / 4
    i = np.arange(modes)
    mirror = i.reshape(-1, 2)[::-1].ravel()
    one = nn[..., i, i]
    one = (one + 1 - one[..., mirror]) / 2
    x = nn.copy()
    x[..., i, i] = 0
    h = (x.sum(-1) / (sites - 1)).reshape(*x.shape[:-2], sites, 2)
    h = (h + 0.5 - h.mean(-2, keepdims=True)).reshape(*x.shape[:-1])
    for s in (0, 1):
        a = x[..., s::2, s::2]
        r = (number - 1) * h[..., s::2] - a.sum(-1)
        v = (r - r.sum(-1, keepdims=True) / (2 * (sites - 1))) / (sites - 2)
        a += v[..., None] + v[..., None, :]
    x[..., i, i] = 0
    a = x[..., 0::2, 1::2]
    r = number * h[..., 0::2] - a.sum(-1)
    c = number * h[..., 1::2] - a.sum(-2)
    a += (r[..., None] + c[..., None, :] - r.mean(-1, keepdims=True)[..., None]) / sites
    x[..., 1::2, 0::2] = np.swapaxes(a, -1, -2)
    x[..., i, i] = h
    m = h[..., mirror]
    x = (1 + x + x[..., mirror, :][..., mirror] - m[..., None] - m[..., None, :]) / 2
    x[..., i, i] = one
    return x


def moments(lib, sites, phase, rank):
    """Raw tables after 0, 1, ..., 30 steps, starting from up on odd and down on even sites."""
    array = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    caps = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
    i, f = ctypes.c_int, ctypes.c_double
    lib.evolve.argtypes = [i, i, array, array, f, f, f, caps, array, array]
    modes = np.arange(2 * sites)
    occupied = (modes % 2 != modes // 2 % 2).astype(float)
    out = np.zeros((STEPS + 1, 2 * sites, 2 * sites))
    out[0] = np.outer(occupied, occupied)
    trace = np.zeros(STEPS)
    if lib.evolve(sites, STEPS, occupied, gates(HOP, phase, WEIGHT, DENSITY), WEIGHT * np.sqrt(DENSITY), ODD, DISTANCE, ranks(rank), out[1:], trace):
        raise RuntimeError("the evolution failed")
    assert abs(trace - 1).max() < 1e-8
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("sites", type=int)
    parser.add_argument("phase", type=float)
    parser.add_argument("rank", type=int)
    parser.add_argument("output")
    args = parser.parse_args()
    lib = library("moments.cc")
    begin = time.perf_counter()
    raw = moments(lib, args.sites, args.phase, args.rank)
    projected = project(raw)
    seconds = time.perf_counter() - begin
    np.savez(args.output, raw=raw, projected=projected, seconds=seconds)
    print(f"{args.sites} sites, phase {args.phase}, rank {args.rank}: {seconds:.2f} s")
