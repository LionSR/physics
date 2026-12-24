"""Single-particle side of the 72-qubit experiment on an open L x L lattice.

Initial states, hopping matrix with flux, and the experiment's Trotter circuit. At
U = 0 a many-body evolution is fixed by the L^2 x L^2 propagator returned here.
"""

import numpy as np
from scipy.linalg import expm

from .lattice import bonds

FLUX = {"0": 0.0, "pi": np.pi}

# Singlets of the state with two holes, as pairs of sites (x, y). The 5 x 5 list is
# the part of the experiment's `initial_states.json` that fits on the lattice. The
# file lists only 13 of the 16 pairs of the 6 x 6 lattice; this list was read from
# the published exact two-point values at the earliest time.
SINGLETS = {
    5: [
        ((1, 1), (0, 1)),
        ((1, 0), (2, 0)),
        ((0, 2), (1, 2)),
        ((4, 2), (4, 3)),
        ((3, 4), (4, 4)),
        ((3, 3), (2, 3)),
        ((1, 3), (0, 3)),
        ((3, 0), (4, 0)),
        ((2, 2), (3, 2)),
        ((4, 1), (3, 1)),
        ((0, 4), (1, 4)),
    ],
    6: [
        ((0, 1), (1, 1)),
        ((0, 2), (1, 2)),
        ((0, 3), (1, 3)),
        ((0, 4), (1, 4)),
        ((1, 0), (2, 0)),
        ((1, 5), (2, 5)),
        ((2, 2), (3, 2)),
        ((2, 3), (3, 3)),
        ((3, 0), (4, 0)),
        ((3, 1), (4, 1)),
        ((3, 4), (4, 4)),
        ((3, 5), (4, 5)),
        ((4, 2), (5, 2)),
        ((4, 3), (5, 3)),
        ((5, 0), (5, 1)),
        ((5, 4), (5, 5)),
    ],
}
# Unpaired up and down spin of the same states.
UNPAIRED = {5: ((0, 0), None), 6: ((0, 0), (0, 5))}

# Neel states with two holes. Row x, column y; U and D are spins, a dot is a hole.
NEEL = {
    4: ("UDUD", ".UD.", "UDUD", "DUDU"),
    5: ("UDUDU", "DUDUD", "U.UD.", "DUDUD", "UDUDU"),
    6: ("UDUDUD", "DUDUDU", "U.UD.D", "DUDUDU", "UDUDUD", "DUDUDU"),
}


def neel_orbitals(L):
    """Sites of the up spins and of the down spins."""
    text = "".join(NEEL[L])
    return [i for i, c in enumerate(text) if c == "U"], [i for i, c in enumerate(text) if c == "D"]


def singlet_orbitals(L):
    """First and second sites of the singlets, unpaired up site, unpaired down site (-1 if absent)."""

    def number(site):
        return -1 if site is None else site[0] * L + site[1]

    first, second = zip(*[(number(a), number(b)) for a, b in SINGLETS[L]], strict=True)
    return np.array(first), np.array(second), *map(number, UNPAIRED[L])


def hopping(L, flux=0.0):
    """Hopping matrix with amplitude -1 and phase exp(i flux x) on the bonds along y."""
    h = np.zeros((L * L, L * L), complex)
    for a, b in bonds(L):
        along_y = b - a == 1
        h[b, a] = -np.exp(1j * flux * (a // L)) if along_y else -1
        h[a, b] = h[b, a].conjugate()
    return h


def circuit_layers(L):
    """Hopping terms in the order of the experiment's fermionic swap network.

    The snake of the Jordan-Wigner order runs through the columns x. Bonds along y
    act where the snake turns, bonds along x act on columns that are adjacent in the
    snake and are followed by an exchange of these columns.
    """
    columns, done, layers = list(range(L)), set(), []

    def add(layer):
        new = [bond for bond in layer if frozenset(bond) not in done]
        done.update(map(frozenset, new))
        if new:
            layers.append(new)

    def turn():
        ends = [columns[-1] if y % 2 == 0 else columns[0] for y in range(L - 1)]
        add([(x * L + y, x * L + y + 1) for y, x in enumerate(ends)])

    def swap(start):
        positions = range(start, L - 1, 2)
        add(
            [
                (columns[p] * L + y, columns[p + 1] * L + y)
                for p in positions
                if abs(columns[p] - columns[p + 1]) == 1
                for y in range(L)
            ]
        )
        for p in positions:
            columns[p], columns[p + 1] = columns[p + 1], columns[p]

    turn()
    while len(done) < 2 * L * (L - 1):
        swap(0)
        if L % 2 == 0:
            turn()
        swap(1)
        if L % 2 == 1:
            turn()
    return layers


def propagator(L, time, flux=0.0, steps=3):
    """exp(-i time h), or its second-order Trotter circuit with `steps` steps. `steps=None` is exact."""
    h = hopping(L, flux)
    if steps is None:
        return expm(-1j * time * h)
    forward = backward = np.eye(L * L, dtype=complex)
    for layer in circuit_layers(L):
        part = np.zeros_like(h)
        for i, j in layer:
            part[i, j], part[j, i] = h[i, j], h[j, i]
        half = expm(-0.5j * time / steps * part)
        forward, backward = half @ forward, backward @ half
    return np.linalg.matrix_power(backward @ forward, steps)


def z_values(U, up_occupation, down_occupation):
    """<Z> = 1 - 2 <n> of all modes from the initial occupations."""
    P = np.abs(U) ** 2
    return np.concatenate([1 - 2 * P @ up_occupation, 1 - 2 * P @ down_occupation])


def singlet_occupation(L):
    """Initial occupation of every site for the state of singlets, for up and down spins."""
    first, second, up, down = singlet_orbitals(L)
    occupation = np.zeros((2, L * L))
    occupation[:, np.concatenate([first, second])] = 0.5
    for spin, orbital in enumerate((up, down)):
        if orbital >= 0:
            occupation[spin, orbital] = 1
    return occupation
