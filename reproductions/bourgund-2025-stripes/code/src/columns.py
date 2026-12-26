"""Exact terms of the Hamiltonian across the chains, for three neighbouring chains at a time.

usage: columns.py output.csv          writes the hopping over two chains at the couplings of the experiment

An atom cannot hop to the next chain, because the potential of the two chains differs by the offset. In second order there remain the exchange of the spins, a
hopping over two chains, and small shifts of the energy. At the parameters of the experiment the second order makes the hopping too strong. The terms here
contain all orders in t_y. Recipe: take the complete Hubbard model of a column of n sites across the chains (t_y, U, offset, no hopping along the chains), keep
the eigenstates that belong to the configurations without doubly occupied sites and with a fixed number of atoms in the higher chains, rotate them onto these
configurations, and subtract the potential. A longer column is the sum of the terms for three sites minus the terms of every bond that belongs to two of them.

The sites of a lattice are numbered along the chains first: site(x, y) = y Lx + x. `high` = 0: the chains 0, 2, ... have the higher potential, 1: the others.
"""
import csv
import itertools
import sys

import numpy as np
from quspin.basis import spinful_fermion_basis_general
from quspin.operators import hamiltonian

from lattice import OFFSET, RAMP, RECOIL_Y, U, couplings, depths, hopping

OFF = dict(check_herm=False, check_symm=False, check_pcon=False)


def occupations(basis, N):
    """Atoms with spin up and down on every site, for all states of a basis."""
    s = basis.states.astype(np.uint64)
    bits = ((s[:, None] >> np.arange(2 * N - 1, -1, -1, dtype=np.uint64)) & np.uint64(1)).astype(np.int8)
    return bits[:, :N], bits[:, N:]


def hop(basis, t, bonds):
    both = [[-t, i, j] for i, j in bonds] + [[-t, j, i] for i, j in bonds]
    return hamiltonian([["+-|", both], ["|+-", both]] if bonds else [], [], basis=basis, dtype=np.float64, **OFF)


def rotation(H, inside):
    """Energies and states of the eigenstates of H that belong to the configurations `inside`, and the rotation of these states onto the configurations."""
    e, v = np.linalg.eigh(H)
    chosen = np.sort(np.argsort(-(v[inside] ** 2).sum(0))[:len(inside)])
    left, _, right = np.linalg.svd(v[np.ix_(inside, chosen)])
    return e[chosen], v[:, chosen], left @ right


def rotated(H, inside, energy):
    """Hamiltonian of these eigenstates, rotated onto the configurations, minus `energy`."""
    e, _, turn = rotation(H, inside)
    return (turn * (e - energy)) @ turn.T


def column(n, high, ty, U, offset, direct=0.0):
    """Matrix elements {(after, before): value} for n sites across the chains. A site is 0 (empty), 1 (up) or 2 (down). direct: direct hopping over two chains."""
    out = {}
    for up, down in itertools.product(range(n + 1), repeat=2):
        if not 0 < up + down <= n:
            continue
        basis = spinful_fermion_basis_general(n, Nf=(up, down))
        u, d = (a.astype(int) for a in occupations(basis, n))
        doubles, above = (u * d).sum(1), (u + d)[:, high::2].sum(1)
        H = hop(basis, ty, [(i, i + 1) for i in range(n - 1)]).toarray() + hop(basis, direct, [(i, i + 2) for i in range(n - 2)]).toarray()
        H = H + np.diag(U * doubles + offset * above)
        for k in np.unique(above[doubles == 0]):
            P = np.flatnonzero((doubles == 0) & (above == k))
            h, states = rotated(H, P, offset * k), [tuple(int(x) for x in row) for row in (u + 2 * d)[P]]
            out |= {(states[i], states[j]): h[i, j] for i, j in itertools.product(range(len(P)), repeat=2)}
    return out


def strings(elements, n):
    """The same operator as a sum of products of creation, annihilation and number operators: {(up operators, down operators, sites): coefficient}."""
    out = {}
    for (after, before), value in elements.items():
        if abs(value) < 1e-12:
            continue
        choices = []
        for t, s in zip(after, before, strict=True):
            if s == t == 0:                  # an empty site: 1 - n_up - n_down
                choices.append([(1, "", ""), (-1, "n", ""), (-1, "", "n")])
            else:
                choices.append([(1, *("n" if s == t == k else "+" if t == k else "-" if s == k else "" for k in (1, 2)))])
        up, down = ([(c[0][k], i) for i, c in enumerate(choices) if c[0][k]] for k in (1, 2))
        basis = spinful_fermion_basis_general(n, Nf=(before.count(1), before.count(2)), double_occupancy=False)
        name = "".join(o for o, _ in up) + "|" + "".join(o for o, _ in down)
        matrix = hamiltonian([[name, [[1.0, *(i for _, i in up), *(i for _, i in down)]]]], [], basis=basis, dtype=np.float64, **OFF).toarray()
        u, d = occupations(basis, n)
        index = {tuple(int(x) for x in row): k for k, row in enumerate(u + 2 * d)}
        sign = matrix[index[after], index[before]]          # order of the operators
        assert abs(abs(sign) - 1) < 1e-12
        for pick in itertools.product(*choices):
            ups, downs = ([(c[k], i) for i, c in enumerate(pick) if c[k]] for k in (1, 2))
            key = "".join(o for o, _ in ups), "".join(o for o, _ in downs), (*(i for _, i in ups), *(i for _, i in downs))
            out[key] = out.get(key, 0) + value * sign * np.prod([c[0] for c in pick])
    return out


def site_pairs(Lx, Ly, dx, dy):
    """All pairs of sites that are dx sites along the chains and dy chains apart."""
    return [(y * Lx + x, (y + dy) * Lx + x + s * dx) for s in ((1, -1) if dx and dy else (1,)) for y in range(Ly - dy) for x in range(Lx) if 0 <= x + s * dx < Lx]


def place(out, operator, sites, factor=1.0):
    """Add an operator on the given sites to {name: [[coefficient, sites ...], ...]}, the form that QuSpin takes."""
    for (up, down, where), value in operator.items():
        out.setdefault(f"{up}|{down}", []).append([factor * value, *(sites[i] for i in where)])


def across(Lx, Ly, high, terms):
    """All terms across the chains. terms[n, a] are the strings of a column of n = 2 or 3 sites whose sites a, a + 2, ... are the higher ones."""
    out, kind = {}, lambda y: 0 if y % 2 == high else 1
    for x in range(Lx):
        for y in range(Ly - 2):
            place(out, terms[3, kind(y)], [(y + s) * Lx + x for s in range(3)])
        for y in range(1, Ly - 2):
            place(out, terms[2, kind(y)], [(y + s) * Lx + x for s in range(2)], -1.0)
    return [[name, c] for name, c in out.items()]


def exchange(Lx, Ly, J):
    """J (S_i S_j - n_i n_j / 4) for all neighbours across the chains, the only term across the chains in the calculations with the exchange only."""
    out = {}
    for x, y in itertools.product(range(Lx), range(Ly - 1)):
        place(out, {("+-", "-+", (0, 1, 0, 1)): J / 2, ("-+", "+-", (0, 1, 0, 1)): J / 2, ("n", "n", (0, 1)): -J / 2, ("n", "n", (1, 0)): -J / 2}, (y * Lx + x, (y + 1) * Lx + x))
    return [[name, c] for name, c in out.items()]


def along(Lx, Ly):
    """The hopping along the chains, in units of t_x, and its second order, in units of t_x^2 / U."""
    first, second = {}, {}
    for x, y in itertools.product(range(Lx - 1), range(Ly)):
        i, j = y * Lx + x, y * Lx + x + 1
        for a, b in ((i, j), (j, i)):
            place(first, {("+-", "", (0, 1)): -1.0, ("", "+-", (0, 1)): -1.0}, (a, b))
            place(second, {("+-", "-+", (0, 1, 0, 1)): 2.0, ("n", "n", (0, 1)): -2.0}, (a, b))
    for x, y in itertools.product(range(Lx - 2), range(Ly)):
        i, m, j = (y * Lx + x + k for k in range(3))
        for a, b in ((i, j), (j, i)):         # hopping over an occupied site
            place(second, {("+-", "n", (1, 0, 2)): -1.0, ("n", "+-", (2, 1, 0)): -1.0, ("+-", "+-", (2, 0, 1, 2)): -1.0, ("+-", "+-", (1, 2, 2, 0)): -1.0}, (a, b, m))
    return [[[name, c] for name, c in part.items()] for part in (first, second)]


def over_two_chains(ty, U, offset, direct=0.0):
    """Size of the hopping of an atom over two chains, for higher or lower chains and for the site in between: empty, or with an atom that forms a triplet or a
    singlet with the moving one. The triplet has the value of two equal spins, the other combination of (up, down) is the singlet."""
    for high, chains in enumerate(("higher", "lower")):
        c = column(3, high, ty, U, offset, direct)
        empty, triplet = (abs(c[after, before]) for after, before in (((0, 0, 1), (1, 0, 0)), ((0, 1, 1), (1, 1, 0))))
        kept, exchanged = c[(0, 1, 2), (1, 2, 0)], c[(0, 2, 1), (1, 2, 0)]
        both = sorted((abs(kept + exchanged), abs(kept - exchanged)), key=lambda v: abs(v - triplet))
        assert abs(both[0] - triplet) < 1e-9 * U
        yield from ((chains, between, v) for between, v in (("empty", empty), ("triplet", triplet), ("singlet", both[1])))


if __name__ == "__main__":
    tx, ty = couplings(RAMP)
    direct = hopping(round(depths(RAMP)[1], 6), 2) * RECOIL_Y          # of an atom directly to the next chain but one, from the bands of the lattice
    found = [[*row, more] for row, (*_, more) in zip(over_two_chains(ty, U, OFFSET), over_two_chains(ty, U, OFFSET, direct), strict=True)]
    rows = [("along the chains", "none", tx, np.nan), ("simple expression", "neglected", ty**2 / OFFSET, np.nan), *found]
    with open(sys.argv[1], "w", newline="", encoding="utf-8") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(["chains", "site in between", "hopping_Hz", "with direct hopping_Hz"])
        out.writerows([a, b, *("" if np.isnan(v) else f"{1e3 * v:.2f}" for v in values)] for a, b, *values in rows)
