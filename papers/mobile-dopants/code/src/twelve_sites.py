"""Twelve sites: spin-projected superposition of determinants, summed over all initial occupation states with one number of electrons.

Three states are compared: ten snapshots of the path in imaginary time, the same with all single exchanges of neighbouring opposite
spins, and the same with hops of the dopant in addition.

usage: twelve_sites.py <electrons> <t'> <U> <part> <parts> <out.npz>
"""
import sys
import time

import gaussianx as ng
import jax
import jax.numpy as jnp
import numpy as np
from gaussianx.models import hubbard_subspace as hs
from gaussianx.models import hubbard_thermal as ht

BETAS = np.array([1.0, 2.0, 2.5, 3.0, 3.5, 4.0])
STATES = (hs.SnapshotGrid(real=0, imag=10), hs.SnapshotGrid(real=0, imag=10, exchange=True), hs.SnapshotGrid(real=0, imag=10, exchange=True, transport=True))


def model(tprime, u):
    """Lattice, Hamiltonian and nearest-neighbour bonds of the twelve-site torus."""
    lattice = ng.lattice.PeriodicLattice.from_supercell((2, -2), (3, 3))
    hop = lambda ds, t: sum(np.asarray(lattice.displaced_hopping(d, t)) for d in ds)
    near = hop(((1, 0), (0, 1)), 1.0)
    return lattice, ng.operator.Hubbard(jnp.asarray(near + hop(((1, 1), (1, -1)), tprime)), u), np.argwhere(np.triu(near != 0, 1)).astype(np.int32)


def main():
    jax.config.update("jax_enable_x64", True)
    electrons, tprime, u, part, parts, out = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
    start = time.time()
    lattice, H, bonds = model(tprime, u)
    orbits, down = ht.FockOrbits.create(lattice, H), electrons // 2
    masks, sizes = orbits.sector(down, electrons - down)
    order = np.random.default_rng(0).permutation(len(sizes))[part::parts]
    translations = ng.lattice.translation_perms(lattice)
    near = ht.Neighborhood.create(lattice, [(1, 0), (1, 1)])
    result, _, _ = hs.transition_batches(
        H, masks[order], sizes[order], translations, jnp.asarray(BETAS), particles=electrons, grids=STATES, exchange_bonds=bonds, exchange_steps=5,
        imag_dt=0.1, substeps=4, rtol=1e-10, batch_size=8, chunk_size=4, extra=hs.microscope_polynomials(lattice, near, doublon="both"))
    c = np.asarray(orbits.average_displacements(result.moments[..., :12], translations))
    # The two diagonals of this cluster are not equivalent: average every distance over the eight point operations.
    images = lambda x, y: [lattice.translate(d)[0] for d in ((x, y), (-y, x), (-x, -y), (y, -x), (x, -y), (-x, y), (y, x), (-y, -x))]
    spin = np.stack([c[..., images(*d)].mean(axis=-1) for d in ((1, 0), (1, 1), (2, 0))], axis=-1)
    np.savez(out, betas=BETAS, log_z=np.asarray(result.log_z), spin=spin, extra=np.asarray(result.moments[..., 13:]))
    print(*sys.argv[1:], len(order), "initial states", f"{time.time() - start:.0f} s", flush=True)


if __name__ == "__main__":
    main()
