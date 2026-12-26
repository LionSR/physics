"""Images of thermal states in which virtual pairs are visible: virtual_pairs.csv.

usage: virtual_pairs.py output.csv [vectors] [workers]

The Hamiltonians of columns.py have no doubly occupied sites. In the complete Hubbard model an atom of a higher chain spends a part of its time on the occupied site
of a lower chain next to it. If the lattice freezes slowly, such a virtual pair ends before the image is taken (freezing.py). If it freezes suddenly, the image
shows an empty site next to a doubly occupied one. This program calculates the second case, which gives the empty sites of virtual pairs the strongest effect.

A configuration of a column without doubly occupied sites stands for a state of the complete column, the one from which columns.py takes its energy. In these states
the program writes down the operators for one site, and for two sites of a column, that look empty. A site with n atoms looks empty with the chance LOSS^n. Their
averages in the thermal state of the Hamiltonian give the image. Pairs along the chains are left out, because they are rarer.

model   exchange (exchange only) or hopping (exchange and hopping over two chains), as in exact_lattice.py, without the small potential W
image   random places    every atom is lost with the chance LOSS, and the empty sites of a share DOUBLES of doubly occupied sites are at random places
        virtual pairs    every atom is lost with the chance LOSS, and the doubly occupied sites are those of the virtual pairs
        virtual pairs, no atom lost    for the test against the complete model (complete_model.py), with its density of holes
holes   density of the holes in the state, the same in both kinds of chains. doubles: doubly occupied sites per site
The correlations are g(d) - 1 = sum <h_i h_j> / sum <h_i><h_j> - 1 without an offset, because the numbers of holes are not fixed. "change" is the difference to the
image with random places at the same doping, and its error comes from groups of random vectors. Sectors with up to 1000 configurations use the exact trace.
"""
import csv
import itertools
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from quspin.basis import spinful_fermion_basis_general
from quspin.tools.evolution import expm_multiply_parallel
from scipy.optimize import brentq, root

from columns import across, column, exchange, hop, occupations, place, rotation, site_pairs, strings
from exact_lattice import EXCHANGE, OFFSET, TY, U, chain_terms
from preparation import configurations, matrix

LOSS, DOUBLES = 0.042, 0.023          # as in code/figure-reproduction/compare.py
DOPINGS, TESTED = (0.15, 0.18, 0.21, 0.25), 0.14          # of the images, and of the holes in the test
MOST_HOLES, EXACT, GROUPS = 6, 1000, 8
DISTANCES = ["0,1", "1,1", "0,2", "0,3", "1,0", "2,0", "3,0"]
LATTICES = (4, 3, 0), (4, 3, 1), (3, 4, 0), (3, 3, 0), (3, 3, 1)          # sites along and across the chains, position of the higher chains


def visible(n, high, functions):
    """For every function of the numbers of atoms in a column of n sites its matrix elements between the states that belong to configurations without doubly occupied sites."""
    out = [{((0,) * n, (0,) * n): float(f(np.zeros((1, n), int))[0])} for f in functions]
    for up, down in itertools.product(range(n + 1), repeat=2):
        if not 0 < up + down <= n:
            continue
        basis = spinful_fermion_basis_general(n, Nf=(up, down))
        u, d = (a.astype(int) for a in occupations(basis, n))
        doubles, above = (u * d).sum(1), (u + d)[:, high::2].sum(1)
        H = hop(basis, TY, [(i, i + 1) for i in range(n - 1)]).toarray() + np.diag(U * doubles + OFFSET * above)
        for k in np.unique(above[doubles == 0]):
            P = np.flatnonzero((doubles == 0) & (above == k))
            _, v, turn = rotation(H, P)
            states, W = [tuple(int(x) for x in row) for row in (u + 2 * d)[P]], v @ turn.T
            for part, f in zip(out, functions, strict=True):
                M = W.T @ (f(u + d)[:, None] * W)
                part |= {(states[i], states[j]): M[i, j] for i, j in itertools.product(range(len(P)), repeat=2)}
    return out


def image_operators(Ly, high, loss):
    """Strings of the operators "site y looks empty", "sites y and z look empty" and "site y has two atoms" for a column."""
    one = [lambda n, y=y: loss ** n[:, y].astype(float) for y in range(Ly)]          # 0^0 = 1
    two = [lambda n, y=y, z=z: loss ** (n[:, y] + n[:, z]).astype(float) for y, z in itertools.combinations(range(Ly), 2)]
    double = [lambda n, y=y: (n[:, y] == 2).astype(float) for y in range(Ly)]
    parts = [strings(m, Ly) for m in visible(Ly, high, one + two + double)]
    return parts[:Ly], parts[Ly:-Ly], parts[-Ly:]


def sector(job):
    """For every number of atoms in the higher chains and every group of random vectors: weight, holes, their products, empty sites in the image, products, doubles."""
    Lx, Ly, high, up, down, betas, vectors, terms, operators = job
    basis, holes, _, above = configurations(Lx, Ly, high, up, down)

    def on(operator, x):
        out = {}
        place(out, operator, [y * Lx + x for y in range(Ly)])
        return matrix(basis, [[name, c] for name, c in out.items()])
    H, (one, two, double) = matrix(basis, terms), ([[on(o, x) for x in range(Lx)] for o in part] for part in operators)
    out = []
    for k in np.unique(above):
        P = np.flatnonzero(above == k)
        inside = lambda m: m[P][:, P].tocsr()
        h, exact = inside(H), len(P) <= EXACT
        if exact:
            e, v = np.linalg.eigh(h.toarray())
        else:
            each = max(1, vectors // GROUPS)
            start = np.random.default_rng([up, down, int(k)]).standard_normal((len(P), GROUPS * each)) / each**0.5
        small = [[[inside(m) for m in row] for row in part] for part in (one, two, double)]
        for b, beta in enumerate(betas):
            psi = v * np.exp(-beta * e / 2) if exact else expm_multiply_parallel(h, a=-beta / 2).dot(np.ascontiguousarray(start))
            chunks = [psi] if exact else np.split(psi, GROUPS, axis=1)
            sums = np.array([image_sums(p, holes[P], small, Lx, Ly) for p in chunks]) * (1 if up == down else 2)
            out.append((b, up + down - int(k), int(k), np.broadcast_to(sums, (GROUPS, sums.shape[1]))))
    return out


def image_sums(psi, holes, operators, Lx, Ly):
    one, two, double = operators
    N, p, site = Lx * Ly, (psi**2).sum(1), lambda x, y: y * Lx + x
    seen = np.empty((N, *psi.shape))
    products, doubles = np.zeros((N, N)), 0.0
    for x, y in itertools.product(range(Lx), range(Ly)):
        seen[site(x, y)] = one[y][x] @ psi
        doubles += (psi * (double[y][x] @ psi)).sum() / N
    for i, j in itertools.combinations(range(N), 2):
        if i % Lx != j % Lx:          # the operators of two columns commute
            products[i, j] = (seen[i] * seen[j]).sum()
    for q, (y, z) in enumerate(itertools.combinations(range(Ly), 2)):
        for x in range(Lx):
            products[site(x, y), site(x, z)] = (psi * (two[q][x] @ psi)).sum()
    return np.concatenate([[p.sum()], p @ holes, ((holes * p[:, None]).T @ holes).ravel(), (seen * psi).sum((1, 2)), (products + products.T).ravel(), [doubles]])


def average(parts, group, density, beta, higher):
    """Averages for the chemical potentials that give both kinds of chains this density of holes."""
    low, high, values = np.array([p[0] for p in parts]), np.array([p[1] for p in parts]), np.array([p[2][group] for p in parts])
    N = len(higher)

    def mean(mu):
        exponent = beta * (mu[0] * low + mu[1] * high)
        w = np.exp(exponent - exponent.max())
        return w @ values[:, 1:] / (w @ values[:, 0])

    def kinds(mu):
        h = mean(mu)[:N]
        return np.array([h[~higher].mean(), h[higher].mean()])
    mu = root(lambda mu: np.log(kinds(mu) / density), [0.8, 0.8], tol=1e-10).x
    assert abs(kinds(mu) - density).max() < 1e-6
    m = mean(mu)
    return m[:N], m[N : N + N**2].reshape(N, N), m[N + N**2 : 2 * N + N**2], m[2 * N + N**2 : -1].reshape(N, N), m[-1]


def image(averages, density, places):
    """Empty sites, their products and the doubly occupied sites in the image."""
    h, both, empty, products, doubles = averages
    if places != "random places":
        return empty, products, doubles
    a = LOSS + DOUBLES / (1 - density)
    return a + (1 - a) * h, a**2 + a * (1 - a) * (h[:, None] + h) + (1 - a) ** 2 * both, DOUBLES


def correlations(empty, products, Lx, Ly):
    out = []
    for dx, dy in (map(int, d.split(",")) for d in DISTANCES):
        ij = site_pairs(Lx, Ly, dx, dy)
        out.append(sum(products[i, j] for i, j in ij) / sum(empty[i] * empty[j] for i, j in ij) - 1 if ij else np.nan)
    return np.array(out)


def table(Lx, Ly, high, model, vectors, workers, betas=(2.5, 3.0)):
    test, N = (Lx, Ly) == (3, 3), Lx * Ly
    columns = {(n, a): strings(column(n, a, TY, U, OFFSET), n) for n in (2, 3) for a in (0, 1)} if model == "hopping" else None
    terms = [*(across(Lx, Ly, high, columns) if columns else exchange(Lx, Ly, EXCHANGE)), *chain_terms(Lx, Ly)]
    operators = image_operators(Ly, high, 0.0 if test else LOSS)
    jobs = [(Lx, Ly, high, up, atoms - up, betas, vectors, terms, operators) for atoms in range(max(1, N - MOST_HOLES), N + 1) for up in range((atoms + 1) // 2, atoms + 1)]
    with ProcessPoolExecutor(workers) as pool:
        found = list(itertools.chain(*pool.map(sector, jobs)))
    higher = (np.arange(N) // Lx) % 2 == high
    for b, beta in enumerate(betas):
        parts, reference = [p[1:] for p in found if p[0] == b], None
        for doping, places in [(None, "virtual pairs, no atom lost")] if test else itertools.product(DOPINGS, ("random places", "virtual pairs")):
            rows = []
            for g in range(GROUPS):
                empty = lambda density: image(average(parts, g, density, beta, higher), density, places)[0].mean() - doping
                density = TESTED if test else brentq(empty, 0.05, 0.22, xtol=1e-7)
                e, products, doubles = image(average(parts, g, density, beta, higher), density, places)
                rows.append([density, doubles, *correlations(e, products, Lx, Ly)])
            rows = np.array(rows)
            reference = rows if places == "random places" else reference
            change = (rows - reference)[:, 2:] if places == "virtual pairs" else np.full((GROUPS, len(DISTANCES)), np.nan)
            yield [f"{Lx} x {Ly}", high, model, f"{beta:g}", doping or "", places], [*rows.mean(0), *change.mean(0), *change.std(0, ddof=1) / GROUPS**0.5]


def main(path, vectors=64, workers=1):
    with open(path, "w", newline="", encoding="utf-8") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(["lattice", "high", "model", "beta", "doping", "image", "holes", "doubles", *DISTANCES,
                      *(f"{d} change" for d in DISTANCES), *(f"{d} change error" for d in DISTANCES)])
        for lattice, model in itertools.product(LATTICES, ("exchange", "hopping")):
            for names, values in table(*lattice, model, vectors, workers):
                out.writerow([*names, *("" if np.isnan(v) else f"{v:.5f}" for v in values)])
            print(*lattice, model, flush=True)
    print("written", path)


if __name__ == "__main__":
    main(sys.argv[1], *(int(a) for a in sys.argv[2:]))
