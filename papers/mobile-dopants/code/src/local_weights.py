"""One hole with weights that are local everywhere: sum over all spin states on 16 and 20 sites, Monte Carlo on 64 and 144 sites.

    log w(s) = sum over all positions of W(3x3) - W(2x3) - W(3x2) + W(2x2)  +  log w_C(s_C) - log w_C,pinned(s_C)

W is the log weight of the spins in an open window, with the hole at rest if the window contains the origin. The last two terms let the
hole move within the open cluster C around the origin (`square`: 9 sites, `diamond`: 13 sites, tables of weights.py). All weights are
positive, so the spins are sampled as a classical system.

usage: local_weights.py <folder with c_<shape>_<t'>.npz> <out.csv> [threads]
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from functools import cache

import numba as nb
import numpy as np

from hole import BETAS, CLUSTERS, NAMES, POINT_GROUP, Torus, basis, connected, hamiltonian_parts, hole_states, observables, occupations, open_hopping
from tables import write

WINDOWS = (((3, 3), 1.0), ((2, 3), -1.0), ((3, 2), -1.0), ((2, 2), 1.0))


@cache
def pinned_window(a, b, tprime, vacancy):
    """log <s|exp(-H/T)|s> [code, beta] of the spins in an open a x b window. Bit k of the code is set for spin up at site k = b x + y."""
    h = open_hopping([(x, y) for x in range(a) for y in range(b)], tprime)
    spins = np.array([k for k in range(a * b) if k != vacancy])
    out = np.full((1 << (a * b), len(BETAS)), np.nan)
    for down in range(len(spins) + 1):
        states = basis(len(spins), down, holes=0)
        e, v = np.linalg.eigh(hamiltonian_parts(h[np.ix_(spins, spins)], states)[1].toarray())
        out[occupations(states)[1].astype(np.int64) @ (1 << spins)] = np.log(v**2 @ np.exp(-np.multiply.outer(e, BETAS)))
    return out


def local_terms(torus, tprime, shape, folder):
    """All terms of log w: sites of the term (bit k of its code belongs to entry k) and table [code, beta]. The hole has the bit 0."""
    terms = []
    for (a, b), sign in WINDOWS:
        for x, y in torus.positions:
            sites = [torus.site((x + i, y + j)) for i in range(a) for j in range(b)]
            terms.append((sites, sign * pinned_window(a, b, tprime, sites.index(0) if 0 in sites else None)))
    if shape != "pinned":
        data = np.load(f"{folder}/c_{shape}_{tprime:g}.npz")
        terms.append(([torus.site(r) for r in CLUSTERS[shape]], data["mobile"] - data["pinned"]))
    return terms


def exact_sum(torus, terms):
    """Correlations [beta, observable] from the sum over all spin states."""
    _, down, up = hole_states(torus.size)
    log_w = sum(table[up[:, sites] @ (1 << np.arange(len(sites)))] for sites, table in terms)
    p = np.exp(log_w - log_w.max(axis=0))
    return np.array([connected(x) for x in (observables(torus, down, up) @ (p / p.sum(axis=0))).T])


@nb.njit(nogil=True)
def chain(up, first, term, bit, table, pairs, kinds, seed, burn, sweeps):
    """Metropolis chain of single spin flips. Returns the mean product of two spins for every kind of pair."""
    np.random.seed(seed)
    sites, total, count = len(up), np.zeros(kinds.max() + 1), np.zeros(kinds.max() + 1)
    code = np.zeros(term.max() + 1, np.int64)
    for i in range(1, sites):
        for k in range(first[i], first[i + 1]):
            code[term[k]] += up[i] * bit[k]
    m = 2.0 * up - 1
    m[0] = 0
    for sweep in range(burn + sweeps):
        for _ in range(sites - 1):
            i = np.random.randint(1, sites)
            sign, change = 1 - 2 * up[i], 0.0
            for k in range(first[i], first[i + 1]):
                c = code[term[k]]
                change += table[term[k], c + sign * bit[k]] - table[term[k], c]
            if np.log(np.random.random()) < change:
                up[i] += sign
                m[i] = -m[i]
                for k in range(first[i], first[i + 1]):
                    code[term[k]] += sign * bit[k]
        if sweep >= burn:
            for p in range(len(kinds)):
                total[kinds[p]] += m[pairs[p, 0]] * m[pairs[p, 1]]
                count[kinds[p]] += 1
    return total / count


def monte_carlo(torus, terms, beta, pool, chains=32, burn=1000, sweeps=15000):
    """Means and standard errors over independent chains of the five correlations."""
    table = np.zeros((len(terms), max(len(t) for _, t in terms)))
    entries = [[] for _ in range(torus.size)]
    for n, (sites, t) in enumerate(terms):
        table[n, :len(t)] = t[:, beta]
        for k, i in enumerate(sites):
            entries[i].append((n, 1 << k))
    first = np.cumsum([0] + [len(e) for e in entries])
    term, bit = np.array([x for e in entries for x in e]).T
    pairs, kinds = [], []
    for kind, d in enumerate(((1, 0), (1, 1))):
        for g in {tuple(g @ np.array(d)) for g in POINT_GROUP}:
            pairs += list(enumerate(torus.translate(g)))
            kinds += [kind] * torus.size
    for kind, (a, b) in enumerate((((1, 0), (1, 1)), ((1, 0), (0, 1)), ((1, 0), (-1, 0)))):  # next to the hole at the origin
        for g in POINT_GROUP:
            pairs.append((torus.site(g @ np.array(a)), torus.site(g @ np.array(b))))
            kinds.append(kind + 2)
    rng = np.random.default_rng(1)
    starts = rng.integers(0, 2, (chains, torus.size))
    starts[:, 0] = 0
    runs = [pool.submit(chain, s, first, term, bit, table, np.array(pairs), np.array(kinds), k, burn, sweeps) for k, s in enumerate(starts)]
    values = np.array([r.result() for r in runs])
    values[:, 2:4] -= values[:, :2]
    return values.mean(axis=0), values.std(axis=0, ddof=1) / np.sqrt(chains)


def main():
    folder, out, threads = sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 8
    rows = []
    with ThreadPoolExecutor(threads) as pool:
        for sites in (16, 20, 64, 144):
            torus, small = Torus(sites), sites <= 20
            for tprime in (0.14, -0.14):
                for shape in ("pinned", "square", "diamond"):
                    terms = local_terms(torus, tprime, shape, folder)
                    summed = exact_sum(torus, terms) if small else None
                    for b, beta in enumerate(BETAS):
                        value, error = (summed[b], np.zeros(len(NAMES))) if small else monte_carlo(torus, terms, b, pool)
                        for name, v, e in zip(NAMES, value, error):
                            rows.append(dict(sites=sites, tprime=tprime, T=round(1 / beta, 4), cluster=shape, observable=name, value=round(v, 5), error=round(e, 5)))
                        print(sites, tprime, shape, round(1 / beta, 4), *value.round(4), "|", *error.round(4), flush=True)
    write(out, rows)


if __name__ == "__main__":
    main()
