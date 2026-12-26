"""Exact state vectors of the light-pulse circuit of arXiv:2511.02125v3 on small clusters.

The programs `run.py` and `check_quspin.py` use this module. It has no command line.

The state is a set of amplitude matrices `(D_dn, D_up)`, one for each number of up electrons. The
preparation starts from qubits, one per site, and populates all of them. The Trotter steps conserve
the number of electrons of each spin, so every matrix then evolves on its own.

Sites are labelled by `(x, y)`. In the first half of a hopping layer the up electrons move on the
bonds of the plaquettes whose corner has even `x` and `y`, and the down electrons on the bonds of
the plaquettes whose corner has odd `x` and `y`. In the second half they exchange plaquettes.
"""

import csv
from functools import lru_cache
from pathlib import Path

import jax
import jax.numpy as jnp
import numpy as np
from scipy.linalg import block_diag, expm

from gaussianx import fock
from gaussianx.lattice import Lattice

DATA = Path(__file__).resolve().parents[2] / "data"
U = 8.0
OMEGA = 4 * np.pi / 3
PULSE = np.pi / OMEGA  # duration 0.75


def released_angles():
    """Parameters of the released circuit, by group and name."""
    with open(DATA / "angles.csv", encoding="utf-8", newline="") as file:
        return {(row["group"], row["name"]): float(row["value"]) for row in csv.DictReader(file)}


def cluster(periods):
    """Periodic square lattice with one bond along `x` and one along `y` per site."""
    if np.any(np.asarray(periods) % 2):
        raise ValueError("The plaquette pattern needs even periods.")
    return Lattice.from_unit_cell(np.eye(2), periods, bonds=[(0, 0, (1, 0)), (0, 0, (0, 1))])


def staggering(lattice):
    """The sign `(-1)^(x+y)` of each site."""
    return 1 - 2 * (lattice.cells.sum(axis=1) % 2)


def hopping(lattice, twist, alpha):
    r"""Matrices of $\sum(\alpha c^\dagger_{r+v}c_r+h.c.)$ in the two halves of a hopping layer.

    The basis is all down orbitals followed by all up orbitals. `twist` holds the sign of a
    closed loop along each period, and `alpha` the hopping along `x` and `y`.
    """
    offsets = lattice.bond_offsets
    targets = np.stack([lattice.translate(v) for v in offsets], axis=1)
    winding = (lattice.cells[:, None] + offsets - lattice.cells[targets]) @ np.linalg.inv(lattice.supercell)
    values = np.asarray(alpha) * np.prod(np.asarray(twist, float) ** np.rint(winding), axis=-1)
    even = lattice.cells % 2 == 0
    first, second = (np.asarray(lattice.hopping_matrix(-values * mask, dtype=complex)) for mask in (even, ~even))
    return block_diag(second, first), block_diag(first, second)


def heisenberg_layer(lattice, angles):
    """Amplitudes of the qubit circuit of Eq. (3), with the qubit of site `i` in bit `i`."""
    n = lattice.n_sites
    spin = 1 - 2 * (np.arange(2**n)[:, None] >> np.arange(n) & 1).astype(np.int8)
    ising = np.zeros(2**n)
    for i, j in zip(lattice.sources, lattice.targets, strict=True):
        ising += spin[:, i] * spin[:, j]

    def on_sites(psi, gates):
        for i, gate in enumerate(gates):
            psi = np.einsum("ab,xby->xay", gate, psi.reshape(-1, 2, 2**i))
        return psi.ravel()

    x = np.array([[0, 1], [1, 0]])
    y_basis = np.array([[1, 1], [1j, -1j]]) / np.sqrt(2)  # columns are the eigenvectors of Y
    signs = staggering(lattice)

    def staggered(angle):
        return [expm(-1j * angle * s * x) for s in signs]

    psi = np.array([1.0 + 0j])
    for s in signs:  # |-> on the sublattice of (0, 0), |+> on the other
        psi = np.kron([1, -s], psi) / np.sqrt(2)
    psi = np.exp(-1j * angles["preparation", "zz"] * ising) * psi
    psi = on_sites(psi, staggered(angles["preparation", "x1"]))
    psi = on_sites(psi, [y_basis.conj().T] * n)
    psi = on_sites(np.exp(-1j * angles["preparation", "yy"] * ising) * psi, [y_basis] * n)
    return on_sites(psi, staggered(angles["preparation", "x2"]))


@lru_cache
def sector(n, n_up):
    """Half-filled space of `n` sites with `n_up` up electrons."""
    return fock.FermionFock(2 * n, (n - n_up, n_up))


@jax.jit
def _interaction(psi, occ_dn, occ_up, angle):
    return jnp.exp(-1j * angle * (occ_dn @ occ_up.T)) * psi


def interaction(psi, space, angle):
    """Apply `exp(-i angle sum_i n_up n_dn)`."""
    s = space.as_spin_sector()
    return _interaction(psi, s.occ_dn, s.occ_up, angle)


def step(psi, space, halves, tau):
    """One Trotter step: interaction, the two halves of the hopping layer, interaction."""
    psi = interaction(psi, space, U * tau / 2)
    for h in halves:
        psi = fock.apply_orbital_lift(psi, expm(1j * tau * h), space)
    return interaction(psi, space, U * tau / 2)


@jax.jit
def _flip(low, high, down, up, c, s):
    """Rotate the electron on one site between spin down (in `low`) and spin up (in `high`)."""
    (i, a, sign_dn), (j, b, sign_up) = down, up
    x, y = low[i[:, None], b], high[a[:, None], j]
    s = 1j * s * sign_dn[:, None] * sign_up
    return (low.at[i[:, None], b].set(c * x + s * y, unique_indices=True),
            high.at[a[:, None], j].set(c * y + s * x, unique_indices=True))


def staggered_spin(psi, lattice, angle):
    r"""Apply $\exp(i\,\mathrm{angle}\sum_r(-1)^{x+y}S^x_r)$, which couples neighbouring sectors."""
    n = lattice.n_sites
    bits = 1 << np.arange(n)
    occupations = [np.asarray(sector(n, k).as_spin_sector().occ_up, dtype=int) for k in range(n + 1)]
    order = [np.argsort(occ @ bits) for occ in occupations]

    def with_site(k, i):
        """Configurations of `k + 1` electrons that contain site `i`, the same without it, and signs."""
        without = np.flatnonzero(occupations[k][:, i] == 0)
        occ = occupations[k][without]
        larger = occupations[k + 1] @ bits
        images = order[k + 1][np.searchsorted(larger, occ @ bits + bits[i], sorter=order[k + 1])]
        return images, without, 1.0 - 2 * (occ[:, :i].sum(axis=1) % 2)

    psi, signs = list(psi), staggering(lattice)
    for i in range(n):
        for k in range(n):  # the flip moves one electron from down to up, past n - k - 1 down electrons
            down, up = with_site(n - k - 1, i), with_site(k, i)
            psi[k], psi[k + 1] = _flip(psi[k], psi[k + 1], down, up, np.cos(angle / 2),
                                       (-1) ** (n - k - 1) * signs[i] * np.sin(angle / 2))
    return psi


def prepare(lattice, twist):
    """Prepared state with one Heisenberg and one Hubbard layer, by number of up electrons."""
    angles, n = released_angles(), lattice.n_sites
    qubits, bits = heisenberg_layer(lattice, angles), 1 << np.arange(n)
    halves = [expm(-1j * angles["preparation", "hopping"] * h) for h in hopping(lattice, twist, (1.0, 1.0))]
    psi = []
    for n_up in range(n + 1):
        space = sector(n, n_up)
        down = np.asarray(space.as_spin_sector().occ_dn, dtype=int)
        masks = np.asarray(space.as_spin_sector().occ_up, dtype=int) @ bits
        order = np.argsort(masks)
        complement = order[np.searchsorted(masks, bits.sum() - down @ bits, sorter=order)]
        # Qubit 0 creates an up electron and qubit 1 a down electron, site after site. Sorting
        # all down operators to the left moves each of them past the up electrons before it.
        passed = np.sum(down * np.cumsum(1 - down, axis=1), axis=1)
        matrix = np.zeros(space.local_dims, dtype=complex)
        matrix[np.arange(len(down)), complement] = (1 - 2 * (passed % 2)) * qubits[down @ bits]
        state = jnp.asarray(matrix)
        for rotation in halves:
            state = fock.apply_orbital_lift(state, rotation, space)
            state = interaction(state, space, -2 * angles["preparation", "interaction"])
        psi.append(state)
    return staggered_spin(psi, lattice, -2 * angles["preparation", "spin"])
