"""Correlations during and after the simulated preparation, and in thermal equilibrium, for one density of holes. In the images of Fig. 2c with 16% to 25% empty sites
it is 14% on average, because the other empty sites are not holes.

usage: preparation_table.py input-folder output-folder [density=0.14]          writes preparation.csv, small_lattices.csv and freezing.csv

input-folder: outputs with the names r<Lx><Ly>_h<high>_T<start>[_<option><value>].npz for ramps and q<Lx><Ly>_h<high>[_<option><value>].npz for thermal states of
preparation.py, and f<Lx><Ly>_h<high>_T<start>.npz of freezing.py. Tables contain the mean over the positions of the higher chains.

preparation.csv: the state at every time and, in the rows "thermal", the thermal state that has the same energy and the same distribution of the conserved numbers
(up and down atoms, atoms in the higher chains). The mean number of empty sites follows from one chemical potential for all chains at the start.
small_lattices.csv: thermal states with the same density of empty sites in the higher and the lower chains, also for other values of the exchange.
freezing.csv: the states before and after the freezing of the lattice, for the complete Hubbard model and for the Hamiltonian without doubly occupied sites (ramps
with the option freeze). "doubles" are doubly occupied sites per site.

Holes: g(d) - 1 = sum <h_i h_j> / sum <h_i><h_j> R - 1. For two chains R = <M N> / <M><N> is the correlation of their numbers of empty sites M and N, so that chains
without a mutual influence give zero for every distribution of these numbers. "undivided": with R = 1. Spins: sum <S_i S_j> / sum s_i s_j with the standard
deviations s. The images are perfect. Errors: half the difference of the two halves of the random vectors, the larger one of the two runs.
"""
import re
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq, root

from columns import site_pairs
from images import write
from lattice import OFFSET, RAMP, U, couplings
from preparation import SHAPES, TIMES

FIRST = 1 + len(TIMES)          # position of the first frozen state, after the start and TIMES
STAGES = {"end of the ramp": 1 + TIMES.index(0), **{s: FIRST + k for k, s in enumerate(SHAPES.values())},
          f"{TIMES[-1]} ms later": FIRST - 1, **{f"{TIMES[-1]} ms later, {s}": FIRST + len(SHAPES) + k for k, s in enumerate(SHAPES.values())}}
COLUMNS = ["0,1", "1,1", "0,2 over low", "0,2 over low undivided", "0,2 over high", "0,2 over high undivided", "spin 1,0", "spin 0,1"]


def read(path):
    z = np.load(path)
    return {k: z[k] for k in z.files}


def pairs(Lx, Ly, dx, dy):
    return np.array(site_pairs(Lx, Ly, dx, dy)).T


def correlations(z, total):
    """COLUMNS from the mean of [1, energy, empty sites, their products, products of spins]; nan if the lattice has no such pair."""
    Lx, Ly, high = (int(z[k]) for k in ("Lx", "Ly", "high"))
    N = Lx * Ly
    _, _, empty, both, spin, double = np.split(total, np.cumsum([1, 1, N, N * N, N * N]))
    both, spin, chain = both.reshape(N, N), spin.reshape(N, N), np.arange(N) // Lx
    member = np.eye(Ly)[chain]
    numbers = (member.T @ both @ member) / np.outer(member.T @ empty, member.T @ empty)

    def holes(d, over=None, divide=True):
        i, j = pairs(Lx, Ly, *d)
        if over is not None:
            keep = ((chain[i] + 1) % 2 == high) == (over == "high")
            i, j = i[keep], j[keep]
        return both[i, j].sum() / (empty[i] * empty[j] * (numbers[chain[i], chain[j]] if divide else 1)).sum() - 1 if len(i) else np.nan

    def spins(d):
        i, j = pairs(Lx, Ly, *d)
        s = np.sqrt(1 - empty - (double if len(double) else 0)) / 2
        return spin[i, j].sum() / (s[i] * s[j]).sum()
    return np.array([holes((0, 1)), holes((1, 1)), *(holes((0, 2), over, divide) for over in ("low", "high") for divide in (True, False)), spins((1, 0)), spins((0, 1))])


def part(z, half):
    return z["sums"] if half is None else z["halves"][:, half]


def averages(z, sums, density):
    """Probability of the values of the conserved numbers for one chemical potential in all chains, and the mean values at every time."""
    atoms, N = z["keys"][:, :2].sum(1), int(z["Lx"] * z["Ly"])

    def weight(mu):
        log = atoms * mu / z["temperature"] + np.log(sums[:, 0, 0])
        w = np.exp(log - log.max())
        return w / w.sum()
    w = weight(brentq(lambda mu: 1 - weight(mu) @ atoms / N - density, -10, 15))
    return w, np.einsum("k,ktq->tq", w, sums / sums[:, :, :1])


def preparation(z, thermal, density, half=None):
    """COLUMNS at every time and for the thermal state, and the temperature of the latter."""
    w, means = averages(z, part(z, half), density)
    end = means[list(z["times"]).index(0)]
    place = {tuple(k): i for i, k in enumerate(thermal["keys"])}
    q = part(thermal, half)[[place[tuple(k)] for k in z["keys"]]]
    scan = np.einsum("k,ktq->tq", w, q / q[:, :, :1])
    table, up = np.array([np.append(correlations(z, m), T) for m, T in zip(scan, thermal["temperatures"], strict=True)]), np.argsort(scan[:, 1])
    assert scan[up[0], 1] < end[1] < scan[up[-1], 1]
    same_energy = np.where(np.isnan(table).any(0), np.nan, PchipInterpolator(scan[up, 1], np.nan_to_num(table[up]))(end[1]))
    return np.array([*(np.append(correlations(z, m), np.nan) for m in means[1:]), same_energy])


def equilibrium(z, density, half=None):
    """COLUMNS for every temperature, with the same density in the higher and the lower chains."""
    N, above, atoms = int(z["Lx"] * z["Ly"]), z["keys"][:, 2], z["keys"][:, :2].sum(1)
    higher = np.arange(N) // int(z["Lx"]) % 2 == int(z["high"])
    out = []
    for t, T in enumerate(z["temperatures"]):
        s = part(z, half)[:, t]

        def mean(mu):
            log = ((atoms - above) * mu[0] + above * mu[1]) / T + np.log(s[:, 0])
            w = np.exp(log - log.max()) / s[:, 0]
            m = (w[:, None] * s).sum(0)
            return m / m[0]
        balance = lambda mu: (lambda e: np.log(np.array([e[~higher].mean(), e[higher].mean()]) / density))(mean(mu)[2:2 + N])
        found = root(balance, [0.8, 0.8], tol=1e-10)
        assert abs(balance(found.x)).max() < 1e-6
        out.append(correlations(z, mean(found.x)))
    return np.array(out)


def combine(tables):
    """Mean over the positions of the higher chain, and the errors. tables: for every position the full result and the ones of the two halves."""
    values, errors = np.array([t[0] for t in tables]), np.array([abs(t[1] - t[2]) / 2 for t in tables])
    there = ~np.isnan(values)
    return np.where(there.any(0), np.where(there, values, 0).sum(0) / np.maximum(there.sum(0), 1), np.nan), np.where(there, errors, 0).max(0)


def groups(folder, letter):
    """Outputs that differ only in the position of the higher chain: (lattice, start, option, value) -> list of paths."""
    found = {}
    for path in sorted(folder.glob(f"{letter}*.npz")):
        Lx, Ly, high, start, option, value = re.fullmatch(letter + r"(\d)(\d)_h(\d)(?:_T([\d.]+))?(?:_([a-z]+)([\d.]+))?\.npz", path.name).groups()
        found.setdefault((f"{Lx} x {Ly}", start or "", option or "", value or ""), []).append(path)
    return found


def stages(paths, density, lattice, start, model, places):
    """Rows of freezing.csv. places: names of the stages and their positions in the outputs."""
    runs = [read(p) for p in paths]
    means = [averages(z, z["sums"], density)[1] for z in runs]
    for name, k in places.items():
        doubles = lambda z, m: m[1] / int(z["Lx"] * z["Ly"]) if model == "complete" else 0.0
        values = [np.append(doubles(z, m[k]), correlations(z, m[k])) for z, m in zip(runs, means, strict=True)]
        yield [lattice, start, model, name, *combine([[v, v, v] for v in values])[0]]


def main(source, target, density=0.14):
    head, rows, frozen = [*COLUMNS, "T/tx", *(f"{c} error" for c in COLUMNS)], [], []
    for (lattice, start, option, value), paths in groups(source, "r").items():
        if option == "freeze":
            frozen += stages(paths, density, lattice, start, "without doubly occupied sites", STAGES)
            continue
        tables = []
        for path in paths:
            z = read(path)
            thermal = read(source / f"q{int(z['Lx'])}{int(z['Ly'])}_h{int(z['high'])}{'_direct1' if option == 'direct' else ''}.npz")
            tables.append([preparation(z, thermal, density, half) for half in (None, 0, 1)])
        values, errors = combine(tables)
        for time, v, e in zip([*(f"{t:g}" for t in z["times"][1:]), "thermal"], values, errors, strict=True):
            rows.append([lattice, start, option, value, time, *v, *e[:-1]])
    write(target / "preparation.csv", ["lattice", "start", "option", "value", "time", *head], rows)
    tx, ty = couplings(RAMP)
    exchange, rows = 4 * ty**2 * U / (U**2 - OFFSET**2) / tx, []
    for (lattice, _, option, value), paths in groups(source, "q").items():
        z = read(paths[0])
        values, errors = combine([[equilibrium(read(p), density, half) for half in (None, 0, 1)] for p in paths])
        for T, v, e in zip(z["temperatures"], values, errors, strict=True):
            rows.append([lattice, option, value, f"{exchange * float(z['factor']):.2f}", f"{T:g}", *v, *e])
    write(target / "small_lattices.csv", ["lattice", "option", "value", "Jy/tx", "T/tx", *COLUMNS, *(f"{c} error" for c in COLUMNS)], rows)
    for (lattice, start, *_), paths in groups(source, "f").items():
        frozen += stages(paths, density, lattice, start, "complete", {str(s): k for k, s in enumerate(read(paths[0])["stages"])})
    write(target / "freezing.csv", ["lattice", "start", "model", "stage", "doubles", *COLUMNS], frozen)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]), *(float(a) for a in sys.argv[3:]))
