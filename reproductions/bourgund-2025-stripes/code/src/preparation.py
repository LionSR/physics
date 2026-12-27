"""The preparation of arXiv:2312.14156 in real time, and thermal states of the same Hamiltonian, on small open lattices.

usage: preparation.py ramp Lx Ly high start output.npz [slower=1] [vectors=16] [workers=1] [direct=0] [tilt=0] [freeze=0]
       preparation.py thermal Lx Ly high output.npz [vectors=16] [workers=1] [direct=0] [factor=1]

ramp: the start is a thermal state of separate chains in the lattice of 30 ms before the end of the ramp, with the same chemical potential in all chains. `start` is
its temperature in units of t_x at that time. The Schroedinger equation is solved with the changing couplings, and then for 20 ms with the final ones.
thermal: thermal states at the end of the ramp, for the temperatures TEMPERATURES in units of the final t_x.

The Hamiltonian at every time contains the exact terms across the chains for the present t_y (columns.py), written as a polynomial in t_y^2, and along the chains
the hopping with its second order in t_x / U. It has no doubly occupied sites. This is the limit of a slow freezing, in which an image shows no virtual pairs.
  slower   factor for the duration of the ramp
  direct   1: also the direct hopping over two chains from the bands of the lattice, -7 Hz at the end of the ramp
  tilt     difference of the potential between two chains at the distance two, in Hz, without an effect on the start
  factor   multiplies the final t_y^2
  freeze   1: an image is taken after the freezing of the lattice, so also evolve the states at the end of the ramp and 20 ms later through it (lattice.py). The
           depths rise linearly or exponentially, because the article does not give the shape.
At most seven sites are empty. Sectors with up to 3000 configurations use the exact trace, larger ones random vectors.
The numbers of up and down atoms and of the atoms in the higher chains are conserved. For each of their values (keys: up, down, above) and for each time or
temperature the output contains the sums over the configurations of the weight, the energy with the final couplings, the empty sites, their products for two
sites, and the products of two spins. `halves` are the same sums from the two halves of the random vectors, for the statistical error.
"""
import itertools
import sys
from concurrent.futures import ProcessPoolExecutor
from math import factorial

import numpy as np
from quspin.basis import spinful_fermion_basis_general
from quspin.operators import hamiltonian
from quspin.tools.evolution import expm_multiply_parallel
from scipy.sparse import csr_matrix, identity

from columns import OFF, across, along, column, occupations, strings
from lattice import END, FREEZE, OFFSET, RAMP, RECOIL_Y, U, couplings, hopping

BEFORE, STEP, HOLD, FREEZE_STEP = 30.0, 0.2, 1.0, 0.02          # start of the evolution before the end of the ramp, time steps during and after it
TIMES = (-15, -10, -8, -6, -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, 6, 8, 10, 12, 14, 16, 18, 20)          # stored, relative to the end of the ramp
SHAPES = {"linear": "frozen linearly", "exponential": "frozen exponentially"}
TEMPERATURES = (1.0, 0.8, 0.6, 0.5, 0.4, 0.33, 0.25, 0.2, 0.15)
ORDERS, EXACT, MOST_HOLES = 5, 3000, 7


def polynomials(n, high, direct):
    """Strings of a column for the powers 1 to ORDERS of (t_y / final t_y)^2, and the largest error of a matrix element."""
    depths = np.linspace(6, 24, 28)            # from 1.6 times the final t_y^2 to 1% of it
    grid = np.array([hopping(round(v, 6)) * RECOIL_Y for v in depths])
    tables = [column(n, high, ty, U, OFFSET, hopping(round(v, 6), 2) * RECOIL_Y * direct) for v, ty in zip(depths, grid, strict=True)]
    powers = ((grid / (hopping(END[1]) * RECOIL_Y)) ** 2)[:, None] ** np.arange(1, ORDERS + 1)
    parts, error = [{} for _ in range(ORDERS)], 0.0
    for key in tables[0]:
        y = np.array([t[key] for t in tables])
        c = np.linalg.lstsq(powers, y, rcond=None)[0]
        error = max(error, abs(powers @ c - y).max())
        for part, value in zip(parts, c, strict=True):
            part[key] = value
    return [strings(p, n) for p in parts], error


def operators(Lx, Ly, high, direct):
    """The parts of the Hamiltonian that belong to the numbers of coefficients()."""
    fits = {(n, a): polynomials(n, a, direct) for n in (2, 3) for a in (0, 1)}
    print(f"largest error of the polynomials {1e3 * max(e for _, e in fits.values()):.2f} Hz", flush=True)
    return [*along(Lx, Ly), *(across(Lx, Ly, high, {key: parts[k] for key, (parts, _) in fits.items()}) for k in range(ORDERS))]


def coefficients(t, **ramp):
    tx, ty = couplings(t, **ramp)
    return np.array([tx, tx**2 / U, *((ty / (hopping(END[1]) * RECOIL_Y)) ** (2 * k) for k in range(1, ORDERS + 1))])


def sectors(N):
    """Numbers of up and down atoms with at most MOST_HOLES empty sites, the largest sectors first."""
    size = lambda s: factorial(N) // (factorial(s[0]) * factorial(s[1]) * factorial(N - sum(s)))
    return sorted(((up, atoms - up) for atoms in range(max(1, N - MOST_HOLES), N + 1) for up in range((atoms + 1) // 2, atoms + 1)), key=size, reverse=True)


def configurations(Lx, Ly, high, up, down):
    """Basis without doubly occupied sites, empty sites, spins, and atoms in the higher chains."""
    basis = spinful_fermion_basis_general(Lx * Ly, Nf=(up, down), double_occupancy=False)
    u, d = occupations(basis, Lx * Ly)
    return basis, 1.0 - u - d, 0.5 * (u.astype(float) - d), (u + d).reshape(-1, Ly, Lx).sum(2)[:, high::2].sum(1)


def matrix(basis, terms):
    return hamiltonian(terms, [], basis=basis, dtype=np.float64, **OFF).tocsr()


def sums(p, energy, empty, spin):
    return np.concatenate([[p.sum(), energy.sum()], p @ empty, ((empty * p[:, None]).T @ empty).ravel(), ((spin * p[:, None]).T @ spin).ravel()])


def number_of_vectors(vectors, size):
    return max(vectors, int(vectors * 200000 / size))


def ramp_sector(job):
    Lx, Ly, high, up, down, temperature, slower, vectors, freeze, static = job
    basis, empty, spin, above = configurations(Lx, Ly, high, up, down)
    matrices = [matrix(basis, s) for s in static]
    pattern = identity(basis.Ns, format="csr") * 1.0          # one sparsity pattern for all parts, so that their sum costs no more than adding the values
    for m in matrices:
        pattern = pattern + abs(m) + csr_matrix((np.ones(m.nnz), m.indices, m.indptr), m.shape)
    pattern.sort_indices()
    row = lambda m: np.repeat(np.arange(basis.Ns, dtype=np.int64), np.diff(m.indptr))
    keys = row(pattern) * basis.Ns + pattern.indices
    aligned = np.zeros((len(matrices), pattern.nnz))
    for k, m in enumerate(matrices):
        np.add.at(aligned[k], np.searchsorted(keys, row(m) * basis.Ns + m.indices), m.data)
    del keys, matrices
    H = lambda c: csr_matrix((c @ aligned, pattern.indices, pattern.indptr), pattern.shape)
    blocks = [np.flatnonzero(above == k) for k in np.unique(above)]
    end = RAMP * slower
    weights = lambda t, **shape: np.append(coefficients(t, slower=slower, **shape), 1.0)          # the last part is the tilt, which is constant and absent at the start
    chains = weights(end - BEFORE * slower)
    chains[2:] = 0
    final = H(weights(end))
    exact = basis.Ns <= EXACT
    count = basis.Ns if exact else number_of_vectors(vectors, basis.Ns)
    twice = (1 if up == down else 2) / (1 if exact else count)
    chunks, parts = np.array_split(np.arange(count), max(1 if exact else 2, count * basis.Ns // 4_000_000)), []

    def step(psi, h, duration):
        return expm_multiply_parallel(h, a=-2j * np.pi * duration).dot(np.ascontiguousarray(psi))

    def measure(psi):
        p, energy = twice * (abs(psi) ** 2).sum(1), twice * (psi.conj() * (final @ psi)).real.sum(1)
        return [sums(p[P], energy[P], empty[P], spin[P]) for P in blocks]

    def images(psi):
        out = []
        for shape in SHAPES if freeze else ():
            image = psi
            for a, b in itertools.pairwise(np.linspace(end, end + FREEZE, round(FREEZE / FREEZE_STEP) + 1)):
                image = step(image, H(weights((a + b) / 2, freeze=shape)), b - a)
            out.append(measure(image))
        return out
    for chunk in chunks:
        r = np.eye(basis.Ns)[:, chunk] if exact else np.stack([np.random.default_rng([up, down, int(v)]).standard_normal(basis.Ns) for v in chunk], 1)
        psi = expm_multiply_parallel(H(chains), a=-0.5 / temperature).dot(np.ascontiguousarray(r)).astype(np.complex128)
        part = [measure(psi)]
        times = np.linspace(end - BEFORE * slower, end, round(BEFORE * slower / STEP) + 1)
        for a, b in itertools.pairwise(times):
            psi = step(psi, H(weights((a + b) / 2)), b - a)
            if any(abs(b - end - t * slower) < 1e-6 for t in TIMES if t <= 0):
                part.append(measure(psi))
        frozen = images(psi)
        for t in range(1, round(TIMES[-1] / HOLD) + 1):
            psi = step(psi, final, HOLD)
            if t * HOLD in TIMES:
                part.append(measure(psi))
        parts.append(part + frozen + images(psi))
    total = np.sum(parts, 0)
    halves = [total, total] if exact else [np.sum(parts[k::2], 0) * count / sum(len(c) for c in chunks[k::2]) for k in (0, 1)]
    return [((up, down, int(above[P[0]])), total[:, i], np.stack(halves)[:, :, i]) for i, P in enumerate(blocks)]


def thermal_sector(job):
    Lx, Ly, high, up, down, vectors, static, c = job
    basis, empty, spin, above = configurations(Lx, Ly, high, up, down)
    H = sum(k * matrix(basis, s) for k, s in zip(c, static, strict=True))
    tx, twice, out = couplings(RAMP)[0], 1 if up == down else 2, []
    for k in np.unique(above):
        P = np.flatnonzero(above == k)
        h, half = H[P][:, P].tocsr(), []
        if len(P) <= EXACT:
            w, v = np.linalg.eigh(h.toarray())
            pairs = [((v**2) @ np.exp(-w / (T * tx)), (v**2) @ (w * np.exp(-w / (T * tx)))) for T in TEMPERATURES]
            half = [pairs, pairs]
        else:
            count = 2 * (number_of_vectors(vectors, len(P)) // 2)
            psi, last, pairs = np.random.default_rng([up, down, int(k)]).standard_normal((len(P), count)) / count**0.5, 0.0, []
            half = [[], []]
            for T in TEMPERATURES:
                b = 1 / (T * tx)
                psi, last = expm_multiply_parallel(h, a=-(b - last) / 2).dot(np.ascontiguousarray(psi)), b
                p, energy = psi**2, psi * (h @ psi)
                pairs.append((p.sum(1), energy.sum(1)))
                for i in (0, 1):
                    half[i].append((2 * p[:, i::2].sum(1), 2 * energy[:, i::2].sum(1)))
        table = lambda some: twice * np.array([sums(p, energy, empty[P], spin[P]) for p, energy in some])
        out.append(((up, down, int(k)), table(pairs), np.stack([table(h) for h in half])))
    return out


def run(function, jobs, workers, path, **about):
    with ProcessPoolExecutor(workers) as pool:
        keys, total, halves = zip(*itertools.chain(*pool.map(function, jobs)), strict=True)
    np.savez_compressed(path, keys=np.array(keys), sums=np.array(total), halves=np.array(halves), **about)
    print("written", path)


def ramp(Lx, Ly, high, start, path, slower=1.0, vectors=16, workers=1, direct=0, tilt=0.0, freeze=0):
    temperature = start * couplings((RAMP - BEFORE) * slower, slower=slower)[0]
    slope = [[tilt / 1e3 * (y - (Ly - 1) / 2) / 2, y * Lx + x] for y in range(Ly) for x in range(Lx)]
    static = [*operators(Lx, Ly, high, direct), [["n|", slope], ["|n", slope]]]
    jobs = [(Lx, Ly, high, *s, temperature, slower, vectors, freeze, static) for s in sectors(Lx * Ly)]
    times = [t * slower if t < 0 else t for t in (-BEFORE, *TIMES)]
    run(ramp_sector, jobs, workers, path, times=times, Lx=Lx, Ly=Ly, high=high, start=start, temperature=temperature, slower=slower, direct=direct, tilt=tilt)


def thermal(Lx, Ly, high, path, vectors=16, workers=1, direct=0, factor=1.0):
    static, c = operators(Lx, Ly, high, direct), coefficients(RAMP) * np.array([1, 1, *(factor**k for k in range(1, ORDERS + 1))])
    jobs = [(Lx, Ly, high, *s, vectors, static, c) for s in sectors(Lx * Ly)]
    run(thermal_sector, jobs, workers, path, temperatures=TEMPERATURES, tx=couplings(RAMP)[0], Lx=Lx, Ly=Ly, high=high, direct=direct, factor=factor)


if __name__ == "__main__":
    kinds = dict(slower=float, vectors=int, workers=int, direct=int, tilt=float, factor=float, freeze=int)
    plain, options = [a for a in sys.argv[2:] if "=" not in a], dict(a.split("=") for a in sys.argv[2:] if "=" in a)
    options = {k: kinds[k](v) for k, v in options.items()}
    if sys.argv[1] == "ramp":
        ramp(*(int(a) for a in plain[:3]), float(plain[3]), plain[4], **options)
    else:
        thermal(*(int(a) for a in plain[:3]), plain[3], **options)
