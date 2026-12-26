"""Compare the mixture with a fixed spin axis with an Ising magnet, a model in which every spin points up or down.

usage: ising_magnet.py

The script solves the magnet exactly on the lattice of the calculation and fits its exchange energy to the calculated correlations,
with one factor for each lattice. It then uses this magnet to estimate two errors of the calculation, from the periodic lattice of
8 x 8 sites and from the uncertain parameters. `supplementary/derivations.md` explains the relation between the two models.
"""
import numpy as np
from scipy.optimize import brentq, minimize_scalar

from compare import HEXAGON, L, MAPS, PARAMETERS, calculated, measured_map, orbit

ERRORS = {0.0265: (0.0003, 0.6, 0.01), 0.26: (0.01, 0.4, 0.01), 0.57: (0.03, 0.2, 0.02), 0.75: (0.03, 0.3, 0.03), 0.97: (0.04, 0.5, 0.04)}
"""Standard errors of t'/t, U/t and T/t for the five lattices, from the paper."""


def torus(coupling, ratio, size=L):
    """Correlations of the magnet on a periodic lattice, as an array over the displacement (x, y).

    `coupling` is the exchange energy along the axes divided by 4T, and `ratio` the exchange along (1, 1) relative to it. The
    transfer matrix adds one row of the lattice.
    """
    rows = 1 - 2 * ((np.arange(2**size)[:, None] >> np.arange(size)) & 1)
    shifted = np.roll(rows, -1, axis=1)
    matrix = np.exp(-coupling * (np.sum(rows * shifted, axis=1)[:, None] + rows @ rows.T + ratio * rows @ shifted.T))
    matrix /= matrix.sum(axis=1).max()
    powers = [np.eye(2**size)]
    for _ in range(size):
        powers.append(powers[-1] @ matrix)
    out = np.empty((size, size))
    for y in range(size):
        pairs = rows.T @ (powers[y] * powers[size - y].T) @ rows
        out[:, y] = [np.mean(np.diagonal(np.roll(pairs, -x, axis=1))) for x in range(size)]
    return out / out[0, 0]


def plane(coupling, steps, *, diagonal):
    """Strength of the correlation after some steps along an axis or a diagonal of an infinite square lattice without order.

    It is a determinant whose entries are Fourier coefficients of a known function (Montroll, Potts and Ward, J. Math. Phys. 4, 308).
    """
    z = np.tanh(coupling)
    a, b = (0, np.sinh(2 * coupling) ** 2) if diagonal else (z * (1 - z) / (1 + z), z * (1 + z) / (1 - z))
    wave = np.exp(2j * np.pi * np.arange(4096) / 4096)
    function = -np.sqrt(1 - a * wave) * np.sqrt(1 - b * wave) / (wave * np.sqrt(1 - a / wave) * np.sqrt(1 - b / wave))
    coefficients = np.fft.fft(function).real / len(wave)
    return np.linalg.det([[coefficients[i - j] for j in range(steps)] for i in range(steps)])


def singly_occupied(tp):
    """Fraction of singly occupied sites in the mixture."""
    return calculated()["longitudinal", tp, 0, 0]["prediction"]


def magnet(tp, factor=1.0, *, size=L, shift=(0, 0, 0)):
    """Correlations of the magnet for the parameters of one lattice, reduced by the fraction of singly occupied sites of the mixture.

    `factor` multiplies the exchange energy, and `shift` changes t'/t, U/t and T/t.
    """
    t_prime, U, T = np.add((tp, *PARAMETERS[tp]), shift)
    single = singly_occupied(tp)
    out = single**2 * torus(factor / (U * T), t_prime**2, size)
    out[0, 0] = single
    return out


def ordering_temperature(tp, factor=1.0):
    """Temperature in units of t below which the magnet orders on an infinite lattice."""
    def condition(K):
        return np.sinh(2 * K) ** 2 - 2 * np.sinh(2 * K) * np.sinh(2 * K * tp**2) - 1

    return factor / (PARAMETERS[tp][0] * brentq(condition, 0.4, 20))


def fits():
    """For every lattice: factor of the exchange energy that fits the mixture best, largest deviation, and number of correlations."""
    out = {}
    for tp in PARAMETERS:
        cells = {(x, y): r["prediction"] for (theory, ratio, x, y), r in calculated().items() if (theory, ratio) == ("longitudinal", tp)}
        del cells[0, 0]
        (x, y), mixture = np.transpose(list(cells)), np.array(list(cells.values()))

        def deviation(factor, tp=tp, x=x, y=y, mixture=mixture):
            return magnet(tp, factor)[x, y] - mixture

        factor = minimize_scalar(lambda f: np.sum(deviation(f) ** 2), bounds=(0.5, 1.2), method="bounded").x
        out[tp] = factor, abs(deviation(factor)).max(), len(cells)
    return out


def larger_torus(tp, factor):
    """Largest change of a correlation up to three steps between 8 x 8 and 10 x 10 sites."""
    x, y = np.transpose(HEXAGON)
    return abs(magnet(tp, factor)[x, y] - magnet(tp, factor, size=L + 2)[x, y]).max()


def large_lattice(factor):
    """Strength of the correlation on the nearly square lattice for steps along the axes and the diagonals.

    The four numbers are the measured value, its error, the averaged mixture on 8 x 8 sites, and an estimate of it for an infinite
    lattice. The estimate subtracts a third of the change of the magnet, because the average keeps a third of the correlation.
    """
    tp, cells, out = MAPS[0], calculated(), {}
    small, measured, coupling = magnet(tp, factor), measured_map(tp), factor / np.prod(PARAMETERS[tp])
    for steps in (1, 2, 3):
        for pair in (((steps, 0), (0, steps)), ((steps, steps), (steps, -steps))):
            value, error = np.transpose([measured[d] for d in pair])
            averaged = np.mean([abs(cells["rotated", tp, *orbit(*d)]["prediction"]) for d in pair])
            infinite = singly_occupied(tp) ** 2 * plane(coupling, steps, diagonal=pair[0][1] > 0)
            out[pair[0]] = np.mean(abs(value)), np.hypot(*error) / 2, averaged, averaged - (abs(small[pair[0]]) - infinite) / 3
    return out


def excess(factor):
    """Mean excess of the mixture with a fixed axis over the experiment on the nearly square lattice, without the axial neighbours.

    The first number is for 8 x 8 sites and the second one for an infinite lattice, both for the displacements of `large_lattice`.
    """
    cells, rows = calculated(), {d: row for d, row in large_lattice(factor).items() if d != (1, 0)}
    # As in `large_lattice`, a displacement (x, y) stands for (x, -y) as well.
    mixture = {(x, y): np.mean([abs(cells["longitudinal", MAPS[0], *orbit(*d)]["prediction"]) for d in ((x, y), (x, -y))]) for x, y in rows}
    small = np.mean([mixture[d] - value for d, (value, *_) in rows.items()])
    # The averaged mixture keeps a third of the change of the magnet.
    return small, small - np.mean([3 * (averaged - estimate) for *_, averaged, estimate in rows.values()])


def peak(factor, size):
    """Structure factor of the magnet at M on the nearly square lattice."""
    values = magnet(MAPS[0], factor, size=size)
    return np.sum(values * (-1) ** np.add.outer(np.arange(size), np.arange(size)))


def calibration(tp, factor):
    """Change of the correlation of axial and of diagonal neighbours for one standard error of the parameters, added in quadrature."""
    changes = [(magnet(tp, factor, shift=step) - magnet(tp, factor, shift=-step)) / 2 for step in np.diag(ERRORS[tp])]
    total = np.sqrt(np.sum(np.square(changes), axis=0))
    return total[1, 0], total[1, 1]


def main():
    results = fits()
    print(f"Fit of the exchange energy to {results[MAPS[0]][2]} correlations of the mixture on every lattice")
    print("t'/t    factor  largest deviation  orders at T/t  experiment  diagonal neighbours: magnet, mixture, magnet without the factor")
    for tp, (factor, worst, _) in results.items():
        diagonal = magnet(tp, factor)[1, 1], calculated()["longitudinal", tp, 1, 1]["prediction"], magnet(tp)[1, 1]
        print(f"{tp:<6}  {factor:.3f}   {worst:.4f}             {ordering_temperature(tp, factor):.3f}          {PARAMETERS[tp][1]:.2f}       ",
              "  ".join(f"{v:+.3f}" for v in diagonal))
    print("\nChanges with a fixed spin axis. In the averaged mixture they are a third of this")
    print("t'/t    one standard error of the parameters, axial and diagonal neighbours  10 x 10 sites, up to three steps")
    for tp, (factor, *_) in results.items():
        axial, diagonal = calibration(tp, factor)
        print(f"{tp:<6}  {axial:.3f}  {diagonal:.3f}{'':54}{larger_torus(tp, factor):.4f}")
    factor = results[MAPS[0]][0]
    print(f"\nSize of the lattice for t'/t = {MAPS[0]}: strength of the correlation")
    print("steps   measured        averaged mixture, 8 x 8 sites  estimate for a large lattice")
    for (x, y), (value, error, averaged, estimate) in large_lattice(factor).items():
        print(f"({x},{y})   {value:.4f}({error:.4f})  {averaged:.4f}                         {estimate:.4f}")
    print("Mean excess with a fixed axis beyond the axial neighbours: {:.3f} on 8 x 8 sites, {:.3f} on a large lattice".format(*excess(factor)))
    print("Peak of the magnet at M:", ", ".join(f"{peak(factor, size):.2f} on {size} x {size} sites" for size in (L, L + 2)))


if __name__ == "__main__":
    main()
