"""Reconstruct the signed logical bond sequence of Appendix D.2."""

from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SIZES = ((4, 4), (5, 5), (6, 5), (6, 6))


def bonds(lx, ly, flux_pi=1, right_first=True):
    """Emit positive horizontal hops and vertical hops with an optional pi flux."""
    order = list(range(lx))
    applied = set()
    schedule = []
    target = (lx - 1) * ly + lx * (ly - 1)

    def offer(i, j, s):
        pair = tuple(sorted((i, j)))
        if pair not in applied:
            applied.add(pair)
            schedule.append((*pair, s))

    def vertical():
        for y in range(ly - 1):
            x = order[-1 if bool(y % 2) != right_first else 0]
            offer(y * lx + x, (y + 1) * lx + x, (-1) ** (x * flux_pi))

    def swap(first):
        for slot in range(first, lx - 1, 2):
            a, b = order[slot : slot + 2]
            if abs(a - b) == 1:
                for y in range(ly):
                    offer(y * lx + a, y * lx + b, 1)
            order[slot], order[slot + 1] = b, a

    for layer in range(2 * lx + 2):
        if lx % 2 or layer == 0:
            vertical()
        swap(0)
        if not lx % 2:
            vertical()
        swap(1)
        if len(applied) == target:
            return schedule
    raise ValueError(f"{target - len(applied)} missing hops")


def initial(lx, ly, hole=None):
    """Spin-block occupations, staggered signs and squared distances."""
    y, x = (a.ravel() for a in np.indices((ly, lx)))
    hx, hy = hole if hole is not None else ((lx - 1) // 2, (ly - 1) // 2)
    d2 = (x - hx) ** 2 + (y - hy) ** 2
    eta = (-1) ** (x + y)
    occ = np.r_[(eta < 0) & (d2 != 0), (eta > 0) & (d2 != 0)]
    return occ.astype(float), eta, d2


def reduce(occ, opposite, eta, d2):
    dn, up = np.split(occ, 2)
    doublon = opposite.diagonal()
    radical = d2 @ (1.0 - dn - up + doublon)
    return {
        "Ms": float(eta @ (up - dn) / len(eta)),
        "D": float(doublon.mean()),
        "Rh": float(np.sqrt(radical)) if radical >= 0 else np.nan,
    }


def half(lx, ly, flux_pi, steps, t, right_first=True):
    """Independent free-fermion control from the single-particle hopping circuit."""
    n = lx * ly
    p = np.eye(n, dtype=complex)
    ang = t / (2 * steps)
    for i, j, sign in bonds(lx, ly, flux_pi, right_first):
        p[[i, j]] = np.cos(ang) * p[[i, j]] + 1j * sign * np.sin(ang) * p[[j, i]]
    return p


def free(lx, ly, flux_pi, steps, t, hole=None, right_first=True):
    """Check all four global observables by free-fermion contractions."""
    x0, eta, d2 = initial(lx, ly, hole)
    n = lx * ly
    p = half(lx, ly, flux_pi, steps, t, right_first)
    q = np.linalg.matrix_power(p.T @ p, steps)
    d, u = [(q.conj() * x) @ q.T for x in x0.reshape(2, n)]
    dn, up = d.diagonal().real, u.diagonal().real
    result = reduce(np.r_[dn, up], dn[:, None] * up, eta, d2)
    var = (np.trace(d + u) - eta @ (abs(d) ** 2 + abs(u) ** 2) @ eta).real
    result["Sstag"] = result["Ms"] ** 2 + var / n**2
    return result


def dimensions(lx, ly):
    """Use the shorter side for columns, as checked against the U=0 control."""
    return min(lx, ly), max(lx, ly)


def steps_at(t):
    """The first four samples include t=0. Early layers inferred from U=0."""
    return 1 if t < 0.1 else 2 if t < 0.2 else 3


def settings(lx, ly):
    for flux in (0, 1):
        for u in (0, 4, 8):
            for k in range(25):
                t = k / 20
                yield 65 + 3 * SIZES.index((lx, ly)), lx, ly, flux, u, t, steps_at(t)


def globals_from_pairs(joint, eta, d2):
    """All four Appendix B observables in GaussianX spin ordering."""
    n = len(eta)
    result = reduce(joint.diagonal(), joint[:n, n:], eta, d2)
    signs = np.r_[-eta, eta]
    result["Sstag"] = float(signs @ joint @ signs) / n**2
    return result
