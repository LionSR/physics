"""Repeat the circuits on eight sites with QuSpin and compare every pair map with `run.py`.

QuSpin exponentiates each layer in the space of eight electrons with every spin polarization. The
bonds, the plaquettes, the initial state and the measurement are written out here again, so the
comparison shares only the list of circuits and the released angles with the production code.

    python code/src/check_quspin.py
"""

from functools import cached_property
from itertools import product
from pathlib import Path

import circuit
import jax
import numpy as np
from quspin.basis import spinful_fermion_basis_general
from quspin.operators import hamiltonian
import run
from scipy.sparse.linalg import expm_multiply

from gaussianx.experiment import Config, run_cli, write_rows

PERIODS = ((2, 2), (-2, 2))
SITES = [(x, y) for x in range(4) for y in range(2)]  # one row pair of the tilted cluster
N = len(SITES)


class Options(Config):
    """Compare the pair maps on eight sites and write one row per map."""

    output: Path = Path("runs/quspin_check.csv")


def locate(x, y):
    """Site equivalent to `(x, y)` and the numbers of periods crossed."""
    for a, b in product(range(-4, 5), repeat=2):
        image = (x - a * PERIODS[0][0] - b * PERIODS[1][0], y - a * PERIODS[0][1] - b * PERIODS[1][1])
        if image in SITES:
            return SITES.index(image), a, b
    raise ValueError((x, y))


def bonds(twist):
    """`(i, j, axis, plaquettes, sign)` for the bond from site `i` to site `j`."""
    for i, (x, y) in enumerate(SITES):
        for axis, (dx, dy) in enumerate(((1, 0), (0, 1))):
            j, a, b = locate(x + dx, y + dy)
            yield i, j, axis, (x, y)[axis] % 2, twist[0] ** abs(a) * twist[1] ** abs(b)


class Check:
    def __init__(self, twist):
        self.basis = spinful_fermion_basis_general(N, Nf=[(k, N - k) for k in range(N + 1)])
        self.bonds = list(bonds(twist))
        self.sign = [(-1) ** (x + y) for x, y in SITES]
        same = [[1.0, i, i] for i in range(N)]
        self.doublons = self.operator([["n|n", same]])
        # `+|-` is S^+, and `-|+` is -S^- because the up operator comes first.
        raising = self.operator([["+|-", [[s, i, i] for i, s in enumerate(self.sign)]]])
        lowering = self.operator([["-|+", [[-s, i, i] for i, s in enumerate(self.sign)]]])
        self.sx, self.sy = (raising + lowering) / 2, (raising - lowering) / 2j  # staggered sums
        # QuSpin's `z` is n - 1/2, so `ZZ = 4 S^z S^z` is the product of (z_up - z_dn) on two sites.
        like = [[1.0, i, j] for i, j, *_ in self.bonds]
        unlike = [[-1.0, i, j] for i, j, *_ in self.bonds] + [[-1.0, j, i] for i, j, *_ in self.bonds]
        self.zz = self.operator([["zz|", like], ["|zz", like], ["z|z", unlike]])

    def operator(self, static):
        checks = dict(check_symm=False, check_herm=False, check_pcon=False)
        return hamiltonian(static, [], basis=self.basis, dtype=np.complex128, **checks).tocsr()

    def hops(self, half, alpha):
        """Up electrons on the plaquettes `half`, down electrons on the others."""
        up, down = [], []
        for i, j, axis, plaquettes, sign in self.bonds:
            (up if plaquettes == half else down).append([alpha[axis] * sign, j, i])
        adjoint = [[[np.conj(a), i, j] for a, j, i in terms] for terms in (up, down)]
        return self.operator([["+-|", up], ["|+-", down], ["+-|", adjoint[0]], ["|+-", adjoint[1]]])

    def prepare(self):
        """The preparation in terms of spin operators, with `Z = 2 S^z` for the qubit of a site."""
        angles = circuit.released_angles()
        a = {name: value for (group, name), value in angles.items() if group == "preparation"}
        psi = np.zeros(self.basis.Ns, dtype=complex)
        psi[self.basis.index("1" * N, "0" * N)] = 1  # all spins up
        psi = expm_multiply(1j * np.pi / 2 * self.sy, psi)  # to the ground state of the staggered S^x
        assert np.isclose(np.vdot(psi, self.sx @ psi).real, -N / 2)
        # In the singly occupied space, the sum of `ZZ` over bonds is `4 S^z S^z`, and `YY` follows
        # from it by a rotation about the staggered x axis.
        psi = expm_multiply(-1j * a["zz"] * self.zz, psi)
        psi = expm_multiply(-1j * a["x1"] * 2 * self.sx, psi)
        psi = expm_multiply(-1j * np.pi / 2 * self.sx, psi)
        psi = expm_multiply(-1j * a["yy"] * -self.zz, psi)
        psi = expm_multiply(1j * np.pi / 2 * self.sx, psi)
        psi = expm_multiply(-1j * a["x2"] * 2 * self.sx, psi)
        for half in (0, 1):
            psi = expm_multiply(-1j * a["hopping"] * self.hops(half, (1, 1)), psi)
            psi = expm_multiply(2j * a["interaction"] * self.doublons, psi)
        return expm_multiply(-2j * a["spin"] * self.sx, psi)

    def step(self, psi, tau, alpha):
        for generator in (-1j * 4 * tau * self.doublons, 1j * tau * self.hops(0, alpha),
                          1j * tau * self.hops(1, alpha), -1j * 4 * tau * self.doublons):
            psi = expm_multiply(generator, psi)
        return psi

    @cached_property
    def pair_operators(self):
        """Map from a displacement to the mean of `Delta_i^+ Delta_{i+r} + h.c.` over the sites."""
        result = {}
        for r in product(range(4), repeat=2):
            partners = [locate(x + r[0], y + r[1])[0] for x, y in SITES]
            moves = [[2 / N, i, j, i, j] for i, j in enumerate(partners)]
            onsite = [[2 / N, i, i] for i in range(N)]
            term = [["n|n", onsite]] if locate(*r)[0] == locate(0, 0)[0] else [["+-|+-", moves]]
            result[r] = self.operator(term)
        return result

    def pairs(self, psi):
        return {r: np.vdot(psi, operator @ psi).real for r, operator in self.pair_operators.items()}


def main(cfg: Options):
    lattice, rows = circuit.cluster(PERIODS), []
    programs = {name: value for name, value in run.circuits().items() if name.endswith(("-2", "-3"))}
    for twist in product((1, -1), repeat=2):
        with jax.enable_x64():
            parts = {k: run.trace(lattice, twist, k, programs)[1] for k in range(N + 1)}
        for k in range(N // 2):  # run.py computes only half of the parts
            assert all(np.allclose(parts[k][name], parts[N - k][name], atol=1e-13) for name in programs)
        maps = {name: sum(part[name] for part in parts.values()) for name in programs}
        check = Check(twist)
        start = check.prepare()
        for name, (tau, alphas) in programs.items():
            psi = start
            for t in range(len(alphas) + 1):
                if t:
                    psi = check.step(psi, tau, alphas[t - 1])
                ours = dict(zip(map(tuple, lattice.cells), maps[name][t], strict=True))
                theirs = check.pairs(psi)
                difference = max(abs(theirs[r] - ours[tuple(lattice.cells[lattice.translate(r)[0]])]) for r in theirs)
                rows.append((*twist, name, t, theirs[0, 0], theirs[1, 0], theirs[1, 1], difference))
    worst = max(row[-1] for row in rows)
    print(f"largest difference {worst:.1e} in {len(rows)} pair maps")
    if worst > 1e-9:
        raise ArithmeticError("QuSpin and run.py disagree")
    columns = "twist_1 twist_2 circuit step pair_0_0 pair_1_0 pair_1_1 max_difference"
    write_rows(cfg.output, rows, columns.split())


if __name__ == "__main__":
    run_cli(Options, main)
