"""Spin correlations of an L x L torus without holes and doublons, sampled from additive weights of small windows.

    log w(x) = sum over positions of W(p x q) - W((p-1) x q) - W(p x (q-1)) + W((p-1) x (q-1)),

where W are the thermal weights of open windows, exact (window_weights.py) or from the superposition (window_superposition.py).

usage: window_sampling.py exact:<npz file>|exchange:<folder>|double:<folder> <windows, for example 2x2,3x3> <sizes, for example 6,8> <out.csv>
"""
import glob
import sys

import numba as nb
import numpy as np

from hole import POINT_GROUP
from tables import write
from window_superposition import BETAS, representatives


@nb.njit(cache=True)
def flip(codes, x, size, site, tables, offset, shapes, sign):
    """Flip one spin, update the codes of all windows that contain it and return the change of the log weight."""
    change = 0.0
    i, j = site // size, site % size
    up = 1 - 2 * x[site]
    for w in range(len(sign)):
        bit = 1
        for p in range(shapes[w, 0]):
            for q in range(shapes[w, 1]):
                r = ((i - p) % size) * size + (j - q) % size
                old, new = codes[w, r], codes[w, r] + up * bit
                change += sign[w] * (tables[offset[w] + new] - tables[offset[w] + old])
                codes[w, r] = new
                bit *= 2
    x[site] += up
    return change


@nb.njit(cache=True)
def chain(size, tables, offset, shapes, sign, seed, burn, keep, stride, start):
    """Metropolis chain with single flips and pairs of flips on neighbouring sites."""
    np.random.seed(seed)
    sites = size * size
    x = start.copy()
    codes = np.zeros((len(sign), sites), np.int64)
    out = np.zeros((keep, sites), np.int8)
    for w in range(len(sign)):
        for r in range(sites):
            bit = 1
            for p in range(shapes[w, 0]):
                for q in range(shapes[w, 1]):
                    codes[w, r] += bit * x[((r // size + p) % size) * size + (r % size + q) % size]
                    bit *= 2
    for sweep in range(burn + keep * stride):
        for _ in range(sites):
            s, t = np.random.randint(sites), -1
            u = np.log(np.random.random())
            change = flip(codes, x, size, s, tables, offset, shapes, sign)
            if np.random.random() < 0.5:
                k, i, j = np.random.randint(4), s // size, s % size
                t = ((i + (k == 0) - (k == 1)) % size) * size + (j + (k == 2) - (k == 3)) % size
                change += flip(codes, x, size, t, tables, offset, shapes, sign)
            if u >= change:
                flip(codes, x, size, s, tables, offset, shapes, sign)
                if t >= 0:
                    flip(codes, x, size, t, tables, offset, shapes, sign)
        if sweep >= burn and (sweep - burn) % stride == stride - 1:
            out[(sweep - burn) // stride] = x
    return out


def transpose(table, p, q):
    """Table of the p x q window from that of the q x p window."""
    codes = np.arange(1 << (p * q))
    new = np.zeros_like(codes)
    for i in range(p):
        for j in range(q):
            new |= ((codes >> (q * i + j)) & 1) << (p * j + i)
    return table[new]


class ExactWeights:
    def __init__(self, path):
        self.data = dict(np.load(path))
        self.betas = self.data["betas"]

    def __call__(self, p, q, b):
        if f"{p}x{q}" not in self.data:
            return transpose(self(q, p, b), p, q)
        codes = np.arange(1 << (p * q))
        occupied = sum((1 + ((codes >> k) & 1)) * 4**k for k in range(p * q))  # one particle per site
        return self.data[f"{p}x{q}"][b][occupied]


class SuperpositionWeights:
    def __init__(self, folder, mode):
        self.folder, self.mode, self.cache = folder, mode, {}
        self.betas = BETAS

    def __call__(self, p, q, b):
        if p * q == 1:
            return np.zeros(2)
        if p < q:
            return transpose(self(q, p, b), p, q)
        if (p, q) not in self.cache:
            files = [np.load(f) for f in glob.glob(f"{self.folder}/{self.mode}-{p}x{q}-*.npz")]
            full = np.full((1 << (p * q), len(self.betas)), np.nan)
            full[np.concatenate([f["codes"] for f in files])] = np.concatenate([f["logw"] for f in files])
            self.cache[p, q] = full[representatives(p, q)]
            assert np.isfinite(self.cache[p, q]).all()
        return self.cache[p, q][:, b]


def sample(source, size, beta, p, q, chains=16, burn=500, keep=2000, stride=5):
    """Mean and standard error over independent chains of C(1,0), C(1,1) and C(2,0)."""
    b = list(source.betas).index(beta)
    orientations = {(p, q), (q, p)}
    parts = [((r, s), c / len(orientations)) for u, v in orientations
             for (r, s), c in (((u, v), 1.0), ((u - 1, v), -1.0), ((u, v - 1), -1.0), ((u - 1, v - 1), 1.0)) if r * s]
    tables = [np.ascontiguousarray(source(r, s, b)) for (r, s), _ in parts]
    offset = np.cumsum([0] + [len(t) for t in tables[:-1]])
    shapes, sign = np.array([s for s, _ in parts]), np.array([c for _, c in parts])
    rng, values = np.random.default_rng(3), []
    for k in range(chains):
        start = rng.integers(0, 2, size * size).astype(np.int64)
        m = 2.0 * chain(size, np.concatenate(tables), offset, shapes, sign, 100 + k, burn, keep, stride, start).reshape(-1, size, size) - 1
        values.append([np.mean([(m * np.roll(m, tuple(-(g @ np.array(d))), (1, 2))).mean() for g in POINT_GROUP]) for d in ((1, 0), (1, 1), (2, 0))])
    return np.mean(values, axis=0), np.std(values, axis=0, ddof=1) / np.sqrt(chains)


def main():
    kind, path = sys.argv[1].split(":")
    source = ExactWeights(path) if kind == "exact" else SuperpositionWeights(path, kind)
    rows = []
    for size in (int(c) for c in sys.argv[3].split(",")):
        for window in sys.argv[2].split(","):
            for beta in (2.0, 3.0, 4.0):
                value, error = sample(source, size, beta, *(int(c) for c in window.split("x")))
                for name, v, e in zip(("C2(1)", "C2(sqrt2)", "C2(2)"), value, error):
                    rows.append(dict(weights=kind, sites=size**2, window=window, T=round(1 / beta, 4), observable=name, value=round(v, 5), error=round(e, 5)))
                print(*rows[-3].values(), flush=True)
    write(sys.argv[4], rows)


if __name__ == "__main__":
    main()
