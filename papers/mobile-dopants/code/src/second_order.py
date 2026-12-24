"""One hole on eight sites: the second-order model of hole.py against the Hubbard model, for growing U at T = t/4.

usage: second_order.py <out.csv>
"""
import sys

import numpy as np
from quspin.basis import spinful_fermion_basis_general
from quspin.operators import hamiltonian

import hole
from tables import write

SITES, T = 8, 0.25


def hubbard(h, u, down, up):
    """Hubbard Hamiltonian and occupations of its basis."""
    b = spinful_fermion_basis_general(SITES, Nf=(up, down))
    links = [[h[i, j], i, j] for i, j in np.argwhere(abs(h) > 1e-12)]
    terms = [["+-|", links], ["|+-", links], ["n|n", [[u, i, i] for i in range(SITES)]]]
    return hamiltonian(terms, [], basis=b, dtype=np.float64, check_symm=False, check_herm=False, check_pcon=False).toarray(), hole.occupations(b)


def averages(torus, sectors):
    """Correlations from the full spectra of all sectors (weight, Hamiltonian, occupations)."""
    z, a = 0.0, 0.0
    for weight, H, (down, up) in sectors:
        e, v = np.linalg.eigh(H)
        p = weight * v**2 @ np.exp(-e / T)
        z, a = z + p.sum(), a + hole.observables(torus, down, up) @ p
    return hole.connected(a / z)


def main():
    hole.SUPERCELLS[SITES] = ((2, 2), (2, -2))
    torus, rows = hole.Torus(SITES), []
    for tprime in (0.14, -0.14):
        h = torus.hopping(tprime)
        for u in (5.6, 11.2, 22.4, 44.8, 179.2):
            hole.U = u
            full, second = [], []
            for down in range((SITES - 1) // 2 + 1):
                weight, up = 2, SITES - 1 - down  # an odd number of spins: every sector and its mirror image
                full.append((weight, *hubbard(h, u, down, up)))
                b = hole.basis(SITES, down)
                second.append((weight, sum(hole.hamiltonian_parts(h, b)).toarray(), hole.occupations(b)))
            for name, x, y in zip(hole.NAMES, averages(torus, full), averages(torus, second)):
                rows.append(dict(sites=SITES, tprime=tprime, T=T, U=u, observable=name, hubbard=round(x, 5), second_order=round(y, 5)))
            print(tprime, u, "largest difference", max(abs(r["hubbard"] - r["second_order"]) for r in rows[-5:]), flush=True)
    write(sys.argv[1], rows)


if __name__ == "__main__":
    main()
