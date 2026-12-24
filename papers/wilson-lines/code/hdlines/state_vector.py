"""Programs for the C++ state-vector code: the 4 x 4 circuit of the experiment, and evolutions on 20 sites.

The code works at half filling, with k up spins and N - k down spins. The 4 x 4 state with
seven up and seven down spins is brought there by a particle-hole transformation of the
down spins, d -> d^+ with a sign on one sublattice, which changes the sign of U.
"""

import itertools
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, cossin

from .circuit import circuit_layers, neel_orbitals
from .lattice import unpack
from .paths import BUILD

RECORD = np.dtype([("up", "<u4"), ("down", "<u4"), ("re", "<f8"), ("im", "<f8")])


def run(program, initial_state, threads):
    """Run a program. Returns {name: samples (shots, 2, sites)} and the printed lines."""
    with tempfile.TemporaryDirectory() as folder:
        files = Path(folder, "program"), Path(folder, "state"), Path(folder, "out")
        files[0].write_text("\n".join(program) + "\n")
        initial_state.tofile(files[1])
        done = subprocess.run(
            [BUILD / "state_vector", files[0], files[1], str(threads), files[2]],
            check=True,
            capture_output=True,
            text=True,
        )
        n_sites, samples = int(program[0]), {}
        for line in program:
            if line.startswith("S "):
                name = line.split()[1]
                masks = np.fromfile(f"{files[2]}_{name}.smp", "<u4").reshape(-1, 2)
                samples[name] = unpack(masks, n_sites)
    return samples, done.stdout.splitlines()


def gate(spin, sites, w):
    numbers = " ".join(f"{z.real:.17g} {z.imag:.17g}" for z in np.asarray(w, complex).ravel())
    return f"G {spin} {' '.join(map(str, sites))} {numbers}"


def rows_of_five(w, rows):
    """Gates that apply the unitary `w` on five sites to every row, as (sites, unitary on four sites).

    The cosine-sine decomposition is w = (A + 1) R (B + 1), where R mixes the last two sites of a row. One gate
    applies R to two rows.
    """
    u, cs, vh = cossin(w, p=4, q=4)
    R = np.diag([1, u[4, 4]]) @ cs[3:, 3:] @ np.diag([1, vh[4, 4]])
    pairs = zip(rows[::2], rows[1::2], strict=True)
    middle = [(a[3:] + b[3:], block_diag(R, R)) for a, b in pairs]
    return [(row[:4], vh[:4, :4]) for row in rows] + middle + [(row[:4], u[:4, :4]) for row in rows]


def evolution(n_sites, hopping, U, times, tau, n_samples, seed):
    """Program for a symmetric splitting of interaction and hopping, sampled at `times`.

    `hopping` lists the gates of one hopping step as (sites, unitary). Half steps of the interaction are merged.
    """
    lines, before = [str(n_sites)], 0.0
    hopping = [gate(spin, sites, w) for spin in (0, 1) for sites, w in hopping]
    stops = {round(t / tau): t for t in times}
    for k in range(max(stops)):
        lines += [f"D {U * (before + tau / 2):.17g}", *hopping]
        before = tau / 2
        if k + 1 in stops:
            lines.append(f"S t{stops[k + 1]:.3f} {n_samples} {seed + k}")
    return lines


def bond_gates(bonds, angle, n_sites):
    """exp(i angle (c_i^+ c_j + h.c.)) on disjoint bonds, two bonds per gate, for both spins."""
    gates, c, s = [], np.cos(angle), np.sin(angle)
    for k in range(0, len(bonds), 2):
        chosen = bonds[k : k + 2]
        sites = [i for bond in chosen for i in bond]
        sites += [i for i in range(n_sites) if i not in sites][: 4 - len(sites)]
        w = np.eye(4, dtype=complex)
        for m in range(len(chosen)):
            w[2 * m : 2 * m + 2, 2 * m : 2 * m + 2] = [[c, 1j * s], [1j * s, c]]
        gates += [gate(spin, sites, w) for spin in (0, 1)]
    return gates


def neel_state(L):
    up, down = neel_orbitals(L)
    state = np.zeros(1, RECORD)
    state["up"] = sum(1 << i for i in up)
    state["down"] = (1 << L * L) - 1 - sum(1 << i for i in down)
    state["re"] = 1
    return state


def undo_particle_hole(samples):
    """Random order of the shots, and down spins instead of missing down spins."""
    samples = samples[np.random.default_rng(0).permutation(len(samples))]
    samples[:, 1] = 1 - samples[:, 1]
    return samples


def neel_circuit(L, U, times, step=None, n_samples=200000, threads=4):
    """Samples of the Neel state with two holes.

    `step=None` is the experiment's circuit, three steps for each time. Otherwise a single
    evolution with the given time step is sampled at all times. Seeds are those of the paper.
    """
    layers = circuit_layers(L)
    last = len(layers) - 1

    def hopping_and_interaction(tau, first, final):
        """One second-order step. Neighbouring half steps of the first layer are merged."""
        out = []
        for m, layer in enumerate(layers):
            out += bond_gates(layer, tau / 2 if m or first else tau, L * L)
        if U:
            out.append(f"D {-U * tau:.17g}")
        for m in range(last, -1, -1):
            if m or final:
                out += bond_gates(layers[m], tau / 2, L * L)
        return out

    samples = {}
    if step is None:
        for t in times:
            program = [str(L * L)]
            for k in range(3):
                program += hopping_and_interaction(t / 3, k == 0, k == 2)
            program.append(f"S t{t:.2f} {n_samples} {int(1000 * t) + int(U)}")
            samples[t] = undo_particle_hole(run(program, neel_state(L), threads)[0][f"t{t:.2f}"])
        return samples
    program, first, stops = [str(L * L)], True, {round(t / step): t for t in times}
    for k in range(1, max(stops) + 1):
        program += hopping_and_interaction(step, first, k in stops)
        first = k in stops
        if first:
            program.append(f"S t{stops[k]:.2f} {n_samples} {k + int(U)}")
    found = run(program, neel_state(L), threads)[0]
    return {t: undo_particle_hole(found[f"t{t:.2f}"]) for t in times}


def permutation_sign(order):
    return (-1) ** sum(a > b for a, b in itertools.combinations(order, 2))


def triplet_state(dimers, doublon):
    """Product of S^z = 0 triplets on the dimers, with an optional doublon."""
    n = len(dimers)
    state = np.zeros(2**n, RECORD)
    for m, choice in enumerate(itertools.product((0, 1), repeat=n)):
        up = [pair[c] for pair, c in zip(dimers, choice, strict=True)]
        down = [pair[1 - c] for pair, c in zip(dimers, choice, strict=True)]
        if doublon is not None:
            up, down = up + [doublon], down + [doublon]
        sign = (-1) ** sum(choice) * permutation_sign(up) * permutation_sign(down)
        state[m] = sum(1 << i for i in up), sum(1 << i for i in down), sign * 2 ** (-n / 2), 0
    return state
