"""Checks on small systems with exact diagonalization or full enumeration."""

import itertools

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh, expm_multiply

from . import contrast, dimers, random_model, state_vector
from .circuit import neel_orbitals, propagator
from .lattice import LineEstimator, constrained_pairs, features
from .open_lattice import OpenLattice
from .torus import Torus, TorusLines


def hubbard(n_sites, particles, hops, U):
    """Hubbard Hamiltonian from QuSpin and the occupations (states, 2, sites) of its basis."""
    from quspin.basis import spinful_fermion_basis_general
    from quspin.operators import hamiltonian

    basis = spinful_fermion_basis_general(n_sites, Nf=particles)
    terms = [["+-|", hops], ["|+-", hops], ["n|n", [[U, i, i] for i in range(n_sites)]]]
    H = hamiltonian(terms, [], basis=basis, dtype=np.complex128, check_symm=False, check_herm=False, check_pcon=False)
    shift = np.arange(2 * n_sites, dtype=np.uint64)[::-1]
    bits = basis.states[:, None].astype(np.uint64) >> shift & np.uint64(1)
    return H.tocsr(), bits.astype(np.int8).reshape(-1, 2, n_sites), basis


def ring_line(boundary, n_sites=10, particles=(4, 4), U=400.0):
    """Line between the two holes of a Hubbard ring in its ground state, for M = 3, 4, 5.

    `boundary` is 1 for periodic and -1 for antiperiodic boundary conditions.
    """
    hops = []
    for i in range(n_sites):
        j = (i + 1) % n_sites
        amplitude = -1.0 if j else -float(boundary)
        hops += [[amplitude, i, j], [amplitude, j, i]]
    H, states, _ = hubbard(n_sites, particles, hops, U)
    psi = eigsh(H.real, k=1, which="SA", ncv=40)[1][:, 0]  # the default of 20 vectors needs three times as many products
    weight = psi**2
    spin = (states[:, 0] - states[:, 1]) / 2
    hole = (1 - states[:, 0]) * (1 - states[:, 1])
    products = spin * np.roll(spin, -1, 1)
    lines = []
    for M in (3, 4, 5):
        pair = weight[:, None] * hole * np.roll(hole, -M, 1)
        path = sum(np.roll(products, -k, 1) for k in range(M))
        lines.append((pair * path).sum() / pair.sum())
    return np.array(lines)


def random_model_enumeration(n_samples=400000):
    """Largest deviation of the Monte Carlo averages from full enumeration on 2 x 2 sites."""
    generator, pairs = np.random.default_rng(3), constrained_pairs(2, opposite_spins=True)
    parameters = np.concatenate([generator.normal(0, 0.8, 8), generator.normal(0, 0.9, len(pairs))])

    def bits(mask):
        return [mask >> i & 1 for i in range(4)]

    states = np.array(
        [[bits(u), bits(d)] for u in range(16) for d in range(16) if sum(bits(u)) == 2 and sum(bits(d)) == 1], np.int8
    )
    F = features(states, pairs)
    weights = np.exp(F @ parameters)
    exact = weights @ F / weights.sum()
    drawn = random_model.sample(4, (2, 1), pairs, parameters, n_samples, seed=5)
    return float(np.abs(features(drawn, pairs).mean(0) - exact).max())


def enumerated_model(F, target, parameters, tolerance=1e-7):
    """The random model without sampling: probabilities of all configurations, whose `features` are the rows of F.

    Newton steps on the convex function log Z - parameters . target, starting from `parameters`. Returns the
    probabilities and the parameters. The particle numbers are fixed, so the covariance is singular.
    """

    def evaluate(parameters):
        exponent = F @ parameters
        weight = np.exp(exponent - exponent.max())
        return weight / weight.sum(), np.log(weight.sum()) + exponent.max() - parameters @ target

    weight, height = evaluate(parameters)
    for _ in range(60):
        mean = weight @ F
        if np.abs(mean - target).max() < tolerance:
            return weight, parameters
        covariance = (F.T * weight) @ F - np.outer(mean, mean)
        change, share = np.linalg.lstsq(covariance, target - mean, rcond=1e-10)[0], 1.0
        while True:
            new_weight, new_height = evaluate(parameters + share * change)
            if new_height <= height - 1e-4 * share * (change @ (target - mean)) + 1e-13 or share < 1e-6:
                break
            share /= 2
        parameters, weight, height = parameters + share * change, new_weight, new_height
    raise RuntimeError("the Newton steps did not converge")


def evolve_with_model(H, psi, F, times):
    """For every time: the time, the probabilities of the exact state, and those of the random model with its averages of F."""
    before, parameters = 0.0, np.zeros(F.shape[1])
    for t in times:
        psi, before = expm_multiply(-1j * (t - before) * H, psi), t
        weight = np.abs(psi) ** 2
        weight /= weight.sum()
        model, parameters = enumerated_model(F, weight @ F, parameters)
        yield t, weight, model


def pair_product(n_sites, pairs, up, basis, doublons=(), triplets=False):
    """Amplitudes of a product of spin pairs, unpaired up spins and doublons in the QuSpin basis.

    The pairs are singlets, or triplets with S^z = 0. `up` and `doublons` list the sites of the others.
    """
    psi = np.zeros(basis.Ns, complex)

    def text(sites):
        return "".join("1" if i in sites else "0" for i in range(n_sites))

    def inversions(sites):
        return sum(a > b for a, b in itertools.combinations(sites, 2))

    for choice in itertools.product((0, 1), repeat=len(pairs)):
        up_sites = [pair[c] for pair, c in zip(pairs, choice, strict=True)] + [*up, *doublons]
        down_sites = [pair[1 - c] for pair, c in zip(pairs, choice, strict=True)] + [*doublons]
        exchanges = inversions(up_sites) + inversions(down_sites) + triplets * sum(choice)
        psi[basis.index(text(up_sites), text(down_sites))] = (-1) ** exchanges
    return psi / np.linalg.norm(psi)


def pairs_4x2(U=4.0, time=0.9):
    """Tests of the states with a holon, a doublon and three spin pairs on an open 4 x 2 lattice.

    Returns the largest norm of the hopping between the two sites of a pair for triplets, where the Pauli principle
    forbids it, the smallest one for singlets, where it is 2, and the largest relative change of the line when holon
    and doublon are exchanged.
    """
    lattice, N = OpenLattice(4, 2, "0", "4 x 2"), 8
    others = sorted(set(range(N)) - set(itertools.chain(*lattice.singlets)))

    def state(doublon, triplets, basis):
        return pair_product(N, lattice.singlets, [], basis, [doublon], triplets)

    inside = {False: [], True: []}
    for a, b in lattice.singlets:
        hopping, _, basis = hubbard(N, (4, 4), [[-1.0, a, b], [-1.0, b, a]], 0.0)
        for triplets, norms in inside.items():
            norms.append(np.linalg.norm(hopping @ state(others[0], triplets, basis)))
    h = lattice.hopping()
    H, states, basis = hubbard(N, (4, 4), [[h[i, j], i, j] for i in range(N) for j in range(N) if h[i, j]], U)
    changes = []
    for triplets in inside:
        lines = [
            LineEstimator(4, 2)(states, np.abs(expm_multiply(-1j * time * H, state(d, triplets, basis))) ** 2)
            for d in others
        ]
        changes.append(np.abs(lines[0] / lines[1] - 1).max())
    return max(inside[True]), min(inside[False]), max(changes)


def dimer_sampler_3x3(time=0.9, flux=np.pi):
    """Line at M = 3, 4 on 3 x 3 sites: state vector from QuSpin, sampler, and its error."""
    L, singlets, up = 3, [(1, 2), (3, 6), (7, 8)], 0
    U = propagator(L, time, flux, None)
    samples = dimers.sample(
        U,
        *zip(*singlets, strict=True),
        up,
        -1,
        dimers.open_lattice_neighbours(L),
        threads=4,
        chains=16,
        keep=4000,
        seed=3,
    )
    estimator = LineEstimator(L)
    value, error = dimers.mean_and_error([estimator(chain) for chain in samples])
    from .circuit import hopping

    h = hopping(L, flux)
    H, states, basis = hubbard(L * L, (4, 3), [[h[i, j], i, j] for i, j in zip(*np.nonzero(h), strict=True)], 0.0)
    psi = expm_multiply(-1j * time * H, pair_product(L * L, singlets, [up], basis))
    return estimator(states, np.abs(psi) ** 2), value, error


def contrast_4x4(samples, time):
    """String contrast from Wick's theorem and from samples of the exact state vector, with its error."""
    pairs, (up, down) = contrast.Pairs(4), neel_orbitals(4)
    orbitals = propagator(4, time)
    exact = contrast.contrast([contrast.product_state_sums(orbitals[:, up], orbitals[:, down], pairs)], pairs)
    total, reduced = contrast.leave_one_out([contrast.sums(b, pairs) for b in np.array_split(samples, 16)])
    return exact, *contrast.contrast_with_error([total], [reduced], pairs)


def cluster_3x4(U=4.0, time=1.0):
    """Doublon number and line on a 3 x 4 torus from QuSpin and from the state-vector program, and the error of its line.

    The shifted boundary with the phase i is of the same kind as in the 20-site clusters.
    """
    torus = Torus(3, 4, shift=1, twist=1j, doublon=(1, 2))
    N, h = torus.n_sites, torus.hopping()
    hops = [[h[i, j], i, j] for i in range(N) for j in range(N) if h[i, j]]
    H, states, basis = hubbard(N, (N // 2, N // 2), hops, U)

    def text(mask):
        return "".join(str(mask >> i & 1) for i in range(N))

    psi = np.zeros(basis.Ns, complex)
    for r in torus.initial_state():
        psi[basis.index(text(int(r["up"])), text(int(r["down"])))] += r["re"]
    weight = np.abs(expm_multiply(-1j * time * H, psi)) ** 2
    estimator = TorusLines(torus)
    exact = weight @ states.prod(1).sum(1), weight @ estimator.per_shot(states)[:, 0]
    samples, printed = state_vector.run(torus.program(U, (time,), 0.05), torus.initial_state(), 4)
    line = estimator.per_shot(samples[f"t{time:.3f}"])[:, 0]
    return exact, (float(printed[0].split()[-1]), line.mean()), line.std() / len(line) ** 0.5


def step_error_3x4(with_pair, U=4.0, tau=0.1, times=(0.6, 1.0, 1.2, 1.5, 2.0)):
    """Relative errors of the line and of the number of doublons that come from the time step, for all times.

    The torus is that of `cluster_3x4`. The gates of the state-vector program act as matrices, so there is no
    sampling error. The error of the splitting is quadratic in the step, so it is 4/3 of the change between the
    steps tau and tau / 2.
    """
    torus = Torus(3, 4, shift=1, twist=1j, doublon=(1, 2) if with_pair else None)
    N = torus.n_sites
    sites = np.array(list(itertools.combinations(range(N), N // 2)))
    place = {int(mask): k for k, mask in enumerate((1 << sites).sum(1))}
    occupied = np.zeros((len(sites), N), np.int8)
    np.put_along_axis(occupied, sites, 1, axis=1)
    states = np.stack(np.broadcast_arrays(occupied[:, None], occupied[None]), axis=2).reshape(-1, 2, N)
    line = TorusLines(torus).per_shot(states)[:, 0].reshape(len(sites), -1)
    doublons = occupied.astype(float) @ occupied.T
    start = np.zeros(line.shape, complex)
    for r in torus.initial_state():
        start[place[int(r["up"])], place[int(r["down"])]] += r["re"]

    def evolve(step):
        u = np.eye(N, dtype=complex)
        for where, w in torus.hopping_gates(step):
            u[where] = w @ u[where]
        hop = np.array([np.linalg.det(u[rows][:, sites].swapaxes(0, 1)) for rows in sites])
        phase, psi, out = np.exp(-0.5j * step * U * doublons), start, {}
        for k in range(1, round(max(times) / step) + 1):
            psi = phase * (hop @ (phase * psi) @ hop.T)
            out[round(k * step, 9)] = [float((np.abs(psi) ** 2 * x).sum()) for x in (line, doublons)]
        return np.array([out[t] for t in times]).T

    return 4 / 3 * (evolve(tau) / evolve(tau / 2) - 1)


def open_lattice_4x2(flux, U=4.0, time=0.9, tau=0.02):
    """Exact evolution of two holes and three singlets on an open 4 x 2 lattice, against QuSpin.

    Returns the rms deviation of all <Z> and <ZZ> in standard errors, and the lines at M = 3, 4 from QuSpin and from
    samples of the state-vector program, with the errors of the latter.
    """
    lattice, N = OpenLattice(4, 2, flux, "4 x 2"), 8
    h = lattice.hopping()
    hops = [[h[i, j], i, j] for i in range(N) for j in range(N) if h[i, j]]
    H, states, basis = hubbard(N, (3, 3), hops, U)
    weight = np.abs(expm_multiply(-1j * time * H, pair_product(N, lattice.singlets, [], basis))) ** 2
    samples = lattice.evolve(U, (time,), tau, seed=1)[time]
    pairs = np.array(list(itertools.combinations(range(2 * N), 2)))
    exact, drawn = weight @ features(states, pairs), features(samples, pairs)
    error, estimator = drawn.std(0) / len(drawn) ** 0.5, LineEstimator(4, 2)
    line = estimator.per_shot(samples).astype(float)
    free = error > 1e-6
    z = (drawn.mean(0) - exact)[free] / error[free]
    return float((z**2).mean() ** 0.5), estimator(states, weight), line.mean(0), line.std(0) / len(line) ** 0.5


def step_error_4x2(flux, U, tau=0.05, times=(0.6, 1.2)):
    """Largest relative error of the line on the open 4 x 2 lattice that comes from the time step.

    It repeats the splitting of the state-vector program with exact matrices, so there is no sampling error.
    """
    lattice, N = OpenLattice(4, 2, flux, "4 x 2"), 8

    def kinetic(directions):
        h = lattice.hopping(directions)
        return hubbard(N, (3, 3), [[h[i, j], i, j] for i in range(N) for j in range(N) if h[i, j]], 0)

    (along_x, states, basis), (along_y, *_) = kinetic("x"), kinetic("y")
    repulsion = U * states.prod(1).sum(1).astype(float)
    start, estimator, errors = pair_product(N, lattice.singlets, [], basis), LineEstimator(4, 2), []
    # Without flux the hops along x and y commute, and one exact step is enough.
    hopping = [(along_x + along_y, tau)] if flux == "0" else [(along_y, tau / 2), (along_x, tau), (along_y, tau / 2)]
    for time in times:
        exact = expm_multiply(-1j * time * (along_x + along_y + diags(repulsion)), start)
        psi = start
        for _ in range(round(time / tau)):
            psi = np.exp(-0.5j * tau * repulsion) * psi
            for h, t in hopping:
                psi = expm_multiply(-1j * t * h, psi)
            psi = np.exp(-0.5j * tau * repulsion) * psi
        lines = [estimator(states, np.abs(v) ** 2) for v in (psi, exact)]
        errors.append(np.abs(lines[0] / lines[1] - 1).max())
    return float(max(errors))
