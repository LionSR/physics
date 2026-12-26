"""One echo of two groups of ions with a finite oscillator, by sparse matrix exponentials.

The program evaluates Eq. (2) of the paper for the printed inputs at one time (4 ms) and one initial state (-y). It
shares no code with the other programs, so it tests both of them, and it shows how many levels the oscillator needs.
"""

from pathlib import Path
from time import perf_counter
from typing import Literal

import numpy as np
import quimb as qu
from scipy.sparse import eye, kron
from scipy.sparse.linalg import expm_multiply

from gaussianx.experiment import Config, cache_or_run, run_cli, write_rows


class Point(Config):
    """One run. Its values define the run id in the table."""

    levels: int
    initial: Literal["x", "y"] = "y"
    time_ms: float = 4.0


class Options(Config):
    """Repeat the echo with several numbers of levels."""

    levels: tuple[int, ...] = (24, 64, 96, 128)
    output: Path = Path("runs/fock.csv")
    root: Path = Path("runs/endpoint")
    force: bool = False
    """Repeat runs that are stored under `root`."""


def calculate(cfg):
    start = perf_counter()
    n = cfg.levels
    a = qu.destroy(n, sparse=True)
    unit = eye(31)
    spins = [qu.spin_operator(p, S=15, sparse=True) for p in "XYZ"]
    total = [kron(s, unit, format="csr") + kron(unit, s, format="csr") for s in spins]
    s2 = sum(s @ s for s in total)
    # The initial state is the lowest eigenvector of Sx or Sy.
    _, vec = np.linalg.eigh(spins["xy".index(cfg.initial)].toarray())
    state = np.kron(np.kron(vec[:, 0], vec[:, 0]), np.eye(n)[0])
    static = 0.18 * kron(total[0], eye(n), format="csr") - 0.5 * kron(eye(31**2), a.getH() @ a, format="csr")
    g = np.array([0.23, 0.09]) * np.exp(-1j * np.pi * np.array([0.056, -0.056])) / np.sqrt(60)
    # The echo changes the sign of the force that does not depend on the spins.
    for sign in (1, -1):
        pop = 2 * spins[2] + sign * 30 * unit
        force = g[0] * kron(pop, unit, format="csr") + g[1] * kron(unit, pop, format="csr")
        interaction = kron(force, a.getH(), format="csr")
        h = (static + interaction + interaction.getH()).tocsr()
        state = expm_multiply((-1j * np.pi * cfg.time_ms) * h, state)
        np.testing.assert_allclose(np.linalg.norm(state), 1, atol=1e-10, rtol=0)
    c = state.reshape(31**2, n)

    def moment(op):
        return float(np.vdot(c, op @ c).real)

    return dict(
        x=moment(total[0]) / 30,
        y=moment(total[1]) / 30,
        z=moment(total[2]) / 30,
        s2=moment(s2) / 930,
        seconds=perf_counter() - start,
    )


def main(options):
    rows = []
    for levels in options.levels:
        point = Point(levels=levels)
        result = cache_or_run(point, lambda _: calculate(point), root=options.root, slug="explicit", force=options.force)
        rows.append(dict(initial=point.initial, time_ms=point.time_ms, levels=levels, **result.metrics, run=result.id))
        print(rows[-1], flush=True)
    write_rows(options.output, rows)
    print("wrote", options.output)


if __name__ == "__main__":
    run_cli(Options, main)
