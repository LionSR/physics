"""Recompute the numbers of the letter and the documents from the tables in data/. Prints one line per claim, exits with 1 on failure."""
import sys

import numpy as np

from common import PROCESSOR, error, read, seconds, value

FAILED = []
ERRORS = read("errors.csv")
BOTH = ("occupations", "pairs")


def claim(text, found, stated, digits=1):
    """Compare numbers after rounding to the digits given in the text."""
    found, stated = (np.atleast_1d(x).astype(float) for x in (found, stated))
    ok = np.array_equal(np.round(found, digits), np.round(stated, digits))
    print("ok  " if ok else "FAIL", text, "|", *np.round(found, digits + 1))
    if not ok:
        FAILED.append(text)


def experiment():
    claim("processor: errors of occupations and pairs", error(PROCESSOR), (9.8, 7.8))
    claim("moments, rank 96", error("moments", 96), (2.6, 2.3))
    claim("windows of 14 sites", error("cores", 14), (0.8, 5.4))
    claim("ratio of the errors of processor and moments", error(PROCESSOR) / error("moments", 96), (3.7, 3.4))
    claim("processor with the symmetries imposed", error(PROCESSOR + ", projected"), (8.0, 6.3))
    claim("ratio of these errors to those of the moments", error(PROCESSOR + ", projected") / error("moments", 96), (3.0, 2.7))
    claim("moments, rank 96, without the final projection", error("moments, not projected", 96), (2.8, 2.5))
    claim("processor without error mitigation", error("processor, raw"), (13.0, 10.5))
    for method, size, stated in (("moments", 96, 2.6), ("cores", 14, 7.1), ("moments", 384, 91.7)):
        claim(f"{method} {size}: median time on one core (s)", seconds(method, size), stated)
    rows = read("distances.csv")
    squares = np.array([r["pairs"] * r["cores 14"] ** 2 for r in rows])
    claim("windows of 14 sites: share of the squared pair error at distances 12 and 13 (%)", 100 * squares[12:14].sum() / squares.sum(), 66, 0)


def interaction():
    phases = sorted({r["phase"] for r in ERRORS if r["phase"] < 1.58})
    moments, windows = (np.array([error(m, n, p) for p in phases]) for m, n in (("moments", 96), ("cores", 14)))
    claim("windows of 14 sites at phase 0", windows[0], (44, 41), 0)
    claim("moments, rank 96: largest error at phases up to pi/2", moments.max(), 8.2)
    claim("better of both methods: largest error", np.minimum(moments, windows).max(), 3.9)
    claim("moments at phase pi: rank 96", error("moments", 96, 3.1416), (12.3, 9.5))
    claim("moments at phase pi: rank 384", error("moments", 384, 3.1416), (4.6, 4.1))


def limits():
    for p in (0.0, 3.1416):
        claim(f"transverse contraction, rank 320 at phase {p}", error("transverse", 320, p), (0.1, 0.6))
    for p in (0.0, 3.1416):
        claim(f"transverse contraction, rank 448 at phase {p}", error("transverse", 448, p), (0.1, 0.3))
    changes = [[1e3 * r[k] for k in BOTH] for r in ERRORS if r["method"] == "transverse" and r["size"] == 320 and r["reference"] == "transverse 448"]
    claim("transverse contraction, largest change between ranks 320 and 448", np.max(changes), 0.3)
    claim("moments, rank 384", error("moments", 384), (1.2, 1.0))
    claim("moments at phase pi/2: rank 128", error("moments", 128, 1.5708), (5.8, 4.4))
    claim("moments at phase pi/2: rank 192", error("moments", 192, 1.5708), (7.4, 5.4))
    claim("16 sites: rank 96", error("moments", 96, sites=16), (3.9, 4.7))
    claim("16 sites at phase 0: rank 96", error("moments", 96, 0.0, 16), (3.4, 10.4))
    claim("16 sites at phase pi: rank 96", error("moments", 96, 3.1416, 16), (22.1, 20.4))
    claim("16 sites at phase pi: rank 384", error("moments", 384, 3.1416, 16), (17.1, 15.6))


def windows_at_strong_interaction():
    phases = [0.8, 1.0, 1.2, 1.5708]
    gap = [(error("moments", 96, phase=x) - error("cores", 14, phase=x)).min() for x in phases]
    claim("windows of 14 sites better than rank 96 for both quantities at 0.8, 1.0, 1.2, pi/2", all(g > 0 for g in gap), True)
    claim("   but not at 0.6", (error("moments", 96, phase=0.6) - error("cores", 14, phase=0.6)).min() > 0, False)
    claim("windows of 14 sites at phase 1.0", error("cores", 14, phase=1.0), (2.2, 2.7))
    claim("moments, rank 96, at phase 1.0", error("moments", 96, phase=1.0), (8.2, 6.2))
    claim("   rank 192 worse than windows at 0.8 and pi/2", all((error("moments", 192, x) > error("cores", 14, x)).all() for x in (0.8, 1.5708)), True)
    shared = sorted({r["phase"] for r in ERRORS if r["sites"] == 16} & {r["phase"] for r in ERRORS if r["sites"] == 60 and r["method"] == "moments" and r["size"] == 96})
    longer = np.array([error("moments", 96, x, 16) - error("moments", 96, x) for x in shared])
    claim("rank 96, pairs: errors on 16 sites larger than on 60 at every phase", (longer[:, 1] > 0).all(), True)
    claim("   occupations: the same below phase 0.8", (longer[np.array(shared) < 0.8, 0] > 0).all(), True)


def controls():
    rows = read("windows.csv")
    pair = lambda **where: [1e3 * value(rows, k, **where) for k in BOTH]
    for width, stated in ((14, (44.3, 41.4)), (18, (0.0, 18.2)), (24, (0.0, 3.5))):
        claim(f"free fermions, windows of {width} sites", pair(phase=0.0, width=width), stated)
    claim("13 against 15 sites at phase 0.4, alternating sign", pair(phase=0.4, sign="alternating"), (83.9, 66.1))
    claim("13 against 15 sites at phase 0.4, fixed sign", pair(phase=0.4, sign="fixed"), (1.9, 7.6))
    claim("13 against 15 sites at phase pi/2, alternating sign", pair(phase=1.5708, sign="alternating"), (0.5, 0.7))
    claim("doubly occupied sites there", value(rows, "double_occupancy", phase=1.5708, sign="alternating"), 0.25, 2)
    rows = read("continuous.csv")
    far = lambda u, other: [value(rows, k, U_circuit=u, U_continuous=other) for k in BOTH]
    claim("circuit against continuous time, U = 2J, J dt = 0.2", far(2, 2.0), (0.011, 0.008), 3)
    claim("circuit against continuous time, U = 10J, J dt = 0.15", far(10, 10.0)[0], 0.09, 2)
    claim("circuit against continuous time, U = 15J, J dt = 0.15", far(15, 15.0)[0], 0.19, 2)
    claim("the same circuit against U = 5.94J", far(15, 5.94)[0], 0.03, 2)


def symmetry():
    claim("largest interaction that the circuit can represent, J dt = 0.2", np.pi / 0.4, 7.9)
    claim("U/J with the same outcomes as 10 at J dt = 0.15", np.pi / 0.15 - 10, 10.9)
    claim("Schmidt rank after the first step, 60 sites", 2.0 ** (60 // 2 - 1), 536870912, 0)
    rows = read("correlations.csv", source="moments 384")
    at = lambda phase, column, step=30.0: value(rows, column, phase=phase, step=step)
    grid = sorted({r["phase"] for r in rows})
    mirrored = [abs(at(a, "double_occupancy") - at(b, "double_occupancy")) for a, b in zip(grid, grid[::-1])]
    claim("double occupancy at phase and pi - phase, rank 384: largest difference", max(mirrored), 0.006, 3)
    exact = value(read("correlations.csv"), "double_occupancy", source="exact", phase=0.0, step=30.0)
    claim("double occupancy at phases 0 and pi, rank 384, minus free fermions", [at(p, "double_occupancy") - exact for p in (0.0, 3.1416)], (0.002, -0.004), 3)
    near = lambda x: min(grid, key=lambda p: abs(p - x))
    claim("range of the covariances after 30 steps at phase 0, exact", value(read("correlations.csv"), "range", source="exact", phase=0.0, step=30.0), 15, 0)
    claim("range of the covariances after 30 steps at phase 0.4, 1.2 and 1.6", [at(near(x), "range") for x in (0.4, 1.2, 1.6)], (4.8, 2.4, 2.4))
    drawn = [value(read("correlations.csv"), "range", source="transverse", phase=x, step=30.0) for x in (0.0, 0.4, 1.5708)]
    claim("   the same in Fig. 1(c) at phase 0, 0.4 and pi/2", drawn, (14.9, 4.9, 2.4))


def one_operator():
    """Eq. (3): the interaction on one of the four Majorana operators of a site, with explicit 4 x 4 matrices."""
    lower, sign, one = np.array([[0, 1], [0, 0]]), np.diag([1.0, -1.0]), np.eye(2)
    up, down = np.kron(lower, one), np.kron(sign, lower)
    g1, g2, g3, g4 = (g for c in (up, down) for g in (c + c.T, -1j * (c - c.T)))
    doubly = np.diag((up.T @ up @ down.T @ down).real)
    electrons = np.diag((up.T @ up + down.T @ down).real)
    worst = 0.0
    for phase in (0.4, 1.5708, 2.7):
        k = np.diag(np.exp(-1j * phase * (doubly - electrons / 2)))  # K up to a phase that depends only on the number of electrons
        found = k.conj().T @ g1 @ k
        worst = max(worst, abs(found - np.cos(phase / 2) * g1 - 1j * np.sin(phase / 2) * g2 @ g3 @ g4).max())
    claim("Eq. (3): largest deviation at phases 0.4, pi/2 and 2.7", worst, 0, 12)


if __name__ == "__main__":
    for part in (experiment, interaction, limits, windows_at_strong_interaction, controls, symmetry, one_operator):
        part()
    print("FAILED:" if FAILED else "all claims agree with the tables", *FAILED, sep="\n" if FAILED else " ")
    sys.exit(bool(FAILED))
