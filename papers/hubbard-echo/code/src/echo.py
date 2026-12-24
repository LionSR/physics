"""Exact Ms, double occupancy and vacancy charge after each Trotter step versus the interaction phase at fixed hopping per step.
usage: python echo.py LX LY JDT STEPS PHASE_OVER_PI [...]   (4x4 with 6 steps needs about 10 GB and 20 minutes per phase)"""
import sys
import numpy as np
import protocol, sector


class Circuit:
    """Neel state with one vacancy, pi flux, identical symmetric steps."""

    def __init__(self, x, y, jdt, phi, m):
        occ, self.eta, _ = protocol.initial(x, y)
        self.n, self.phi, self.occ = x * y, phi, occ.reshape(2, -1).astype(int)
        a = [(i, j, 1j * s, jdt / 2) for i, j, s in protocol.bonds(x, y, 1)]
        self.layers = [([a, a], [a[::-1], a[::-1]])] * m
        self.filling = self.occ.sum(1)

    def inputs(self):
        yield self.occ, 1.0


def run(x, y, jdt, phi, m):
    """Per step: magnetization, double occupancy per site, net charge left on the initial vacancy."""
    c = Circuit(x, y, jdt, phi, m); n = c.n; v = int(np.flatnonzero(c.occ.sum(0) == 0)[0]); out = []
    for j in sector.solve(c, history=True).real:
        dn, up = np.diag(j)[:n], np.diag(j)[n:]
        out.append((float(c.eta @ (up - dn) / n), float(np.trace(j[:n, n:]) / n), float(1 - dn[v] - up[v])))
    return out


if __name__ == "__main__":
    x, y, jdt, m = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
    for p in sys.argv[5:]:
        for k, r in enumerate(run(x, y, jdt, float(p) * np.pi, m), 1):
            print(x, y, jdt, p, k, *["%.6f" % v for v in r], flush=True)
