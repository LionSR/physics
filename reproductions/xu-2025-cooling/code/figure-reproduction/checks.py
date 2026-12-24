"""Print the numbers of supplementary/checks.md and supplementary/panels.md.

usage: checks.py
"""
from itertools import product

import numpy as np

import compare
from common import read
from compare import D2, MOMENT, SIGN, T0, U, X, Y, measured, moments, predictions, published, score, source, spins, staggered, virtual_hops
from fig02_temperature import crossing, moment_curves
from fig03_boundaries import curves

ENERGY = -0.669437  # ground-state energy of the square-lattice Heisenberg antiferromagnet per spin and J, Phys. Rev. B 56, 11678 (1997)


def few_sites(bonds, u, last_term=True):
    """Correlations between all sites of a small cluster with one atom per site, from exact diagonalization.

    Returns those of the Hubbard model, the formula for virtual hops with the ground state of the Heisenberg model, as in the second theory,
    and the same formula with the spin state that belongs to the exact ground state of the Hubbard model. The bonds are pairs (a, b) with a < b.
    """
    sites = 1 + max(b for _, b in bonds)
    states = np.array([s for s in product((0, 1), repeat=sites) if 2 * sum(s) == sites])  # 1 for the sites with spin up
    size, index = len(states), {tuple(s): k for k, s in enumerate(states)}
    hop, exchange, w = np.zeros((size, size)), np.zeros((size, size)), np.zeros((sites, sites))
    for a, b in bonds:
        w[a, b] = w[b, a] = 1 / u**2
        for k, s in enumerate(states):
            swapped = s.copy()
            swapped[[a, b]] = s[[b, a]]
            j = index[tuple(swapped)]
            exchange[j, k] += 2  # the product of the Pauli matrices of two spins is twice their exchange minus one
            exchange[k, k] -= 1
            if j != k:
                hop[j, k] = -((-1.0) ** s[a + 1:b].sum())
    one = np.eye(size)
    vectors = np.linalg.eigh(np.kron(hop, one) + np.kron(one, hop) + u * np.diag((states @ states.T).ravel()))[1]
    exact = correlations(vectors[:, 0], (states[:, None] - states).reshape(-1, sites))

    # The states without a real hop are the lowest ones. The polar factor of their part with one atom on every site maps them to states of the spins.
    singly = [size * k + index[tuple(1 - s)] for k, s in enumerate(states)]
    left, _, right = np.linalg.svd(vectors[singly, :size])
    laplacian = lambda a: np.diag(a.sum(axis=1)) - a
    formulas = []
    for state in (np.linalg.eigh(exchange)[1][:, 0], (left @ right)[:, 0]):
        c = correlations(state, 2 * states - 1)
        formulas.append(c - laplacian(w) @ c - c @ laplacian(w) + last_term * laplacian(w * (1 + c)))
    return exact, *formulas


def correlations(state, spin):
    return (spin.T * state**2) @ spin


def four_sites(u, last_term=True):
    """Largest error of the formula for virtual hops on a ring of four sites, where the symmetry fixes the spin state."""
    exact, formula, _ = few_sites(((0, 1), (1, 2), (2, 3), (0, 3)), u, last_term)
    return np.abs(formula - exact).max()


def causes():
    """Two contributions to the error of the formula on 2 x 3 sites at the repulsion of the experiment, for sites 0, 1, 2 and 3 steps apart.

    The first comes from the change of the spin state, the second from higher orders in t/U. Positive: the exact correlation is stronger.
    """
    exact, formula, with_exact_spins = few_sites(((0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5)), U)
    y, x = np.divmod(np.arange(6), 3)
    steps = np.abs(np.subtract.outer(x, x)) + np.abs(np.subtract.outer(y, y))
    return [[(-1) ** k * change[steps == k].mean() for change in (with_exact_spins - formula, exact - with_exact_spins)] for k in range(4)]


def nearest_at_low_temperature():
    """Correlation of nearest neighbours averaged over T/t < 0.05, and the value that follows from the known ground-state energy."""
    return np.mean([r["nearest"] for r in read("thermometer.csv") if r["T"] < 0.05]), 4 / 3 * ENERGY / 2


def sampling():
    """For every theory the largest ratio of a numerical error to the error bar of the measurement, by kind of error."""
    d2, _, error = measured()
    width = dict(zip(d2, error))
    rows = [r for r in read("errors.csv") if r["T"] == T0]
    return {t: {k: max(abs(r[k]) / width[r["d2"]] for r in rows if r["theory"] == t) for k in ("mc_se", "shift", "direct", "size")} for t in ("heisenberg", "dressed")}


def size_effect(temperature, d2, theory="heisenberg"):
    """Change of a correlation from 512 to 2,048 spins, with the sign of antiferromagnetic order."""
    return next(r["size"] for r in read("errors.csv") if (r["T"], r["theory"], r["d2"]) == (temperature, theory, d2)) * (-1) ** d2


def thermometers():
    """Temperatures at which the theories give the measured moment, its upper and its lower error bar. nan: this value is not reached."""
    r = source("moment")[0]
    return {t: [crossing(curve, r["value"] + shift) for shift in (0, r["err_hi"], -r["err_lo"])] for t, curve in moment_curves().items()}


def shell_choice():
    """Numbers of distances within the error bar if only one of the two inequivalent displacements at distance 5, sqrt50 and sqrt65 is used."""
    d2, value, error = measured()
    out = {}
    for theory, c in (("spins only", spins(T0)), ("virtual hops", virtual_hops(spins(T0)))):
        for choice in ({25: (5, 0), 50: (7, 1), 65: (8, 1)}, {25: (4, 3), 50: (5, 5), 65: (7, 4)}):
            y = dict(zip(d2, staggered(c, d2))) | {k: abs(c[10 + j, 10 + i]) for k, (i, j) in choice.items()}
            out.setdefault(theory, []).append(score(np.array(list(y.values())), value, error)[1])
    return out


def structure_factor(c):
    """Fourier sum over all displacements shorter than nine sites: the value at (pi, pi) and the cut along the diagonal of the published map."""
    inside = D2 < 81
    steps = np.arange(64)
    qx, qy = np.pi * steps / 32, np.pi * (63 - steps) / 32
    phase = np.exp(1j * (np.outer(qx, X[inside]) + np.outer(qy, Y[inside])))
    return (SIGN * c)[inside].sum(), (phase @ c[inside]).real


def moment_of(simulation):
    """Squared staggered moment of a published simulation at U/t = 8 and T/t = 0.1, where the published probability of a doubly occupied site is 0.0551 (Extended Data Fig. 4c)."""
    onsite = 1 - 2 * 0.0551
    return (onsite + sum(simulation[d2] for d2 in D2[MOMENT & (D2 > 0)])) / 113


def edge(sites):
    """Scores of both theories before and after adding the effect of an edge, estimated from the published simulations at T/t = 0.1 and U/t = 8.

    The effect is the simulation with open boundaries minus an infinite lattice. For the infinite lattice, 16 x 16 sites with periodic boundaries
    are corrected for their size, with an error that falls as 1/L. Its size comes from 12 x 12 and 16 x 16 sites, or from 512 and 2,048 spins of the
    Heisenberg model. Yields the largest change, the number of distances, the scores, and the difference of nearest neighbours in error bars.
    """
    small, large = (published(0.1, "ED7a", 8, n, "periodic") for n in (144, 256))
    finite = published(0.1) if sites == 144 else published(0.1, "ED7a", 8, sites)
    d2, value, error = measured()
    keep = [k in finite and k in small for k in d2]
    d2, value, error = d2[keep], value[keep], error[keep]
    left = 1 / 16 - 1 / 2048**0.5
    for growth in ([(large[k] - small[k]) / (1 / 12 - 1 / 16) for k in d2], [size_effect(0.1, k) / (1 / 512**0.5 - 1 / 2048**0.5) for k in d2]):
        effect = np.array([finite[k] - large[k] for k in d2]) - left * np.array(growth)
        out = []
        for c in (spins(T0), virtual_hops(spins(T0))):
            y = staggered(c, d2)
            out.append((score(y, value, error)[1], score(y + effect, value, error)[1], (y + effect - value)[0] / error[0]))
        yield effect[0], len(d2), out


def main():
    d2, value, error = measured()
    theories = predictions(d2)
    d = np.sqrt(d2)

    print("Formula for virtual hops, exact ring of four sites. U/t, largest error, largest error without the last term")
    for u in (20, 40, 80):
        print(f"  {u}: {four_sites(u):.1e} {four_sites(u, False):.1e}")
    print("Error of the formula on 2 x 3 sites at U/t = 8.3 for sites 0, 1, 2 and 3 steps apart (from the spin state, from higher orders)")
    print(" ", *("{:+.4f} {:+.4f};".format(*parts) for parts in causes()))
    print("Nearest neighbours at T/t < 0.05 and from the known ground-state energy: {:.4f} {:.4f}".format(*nearest_at_low_temperature()))
    print("Largest ratio of numerical error to error bar (statistics, second half - first half, estimators, lattice size)")
    for theory, ratios in sampling().items():
        print(f"  {theory}:", *(f"{x:.3f}" for x in ratios.values()))
    scan = read("thermometer.csv")
    print("Temperature scan: largest R-hat and largest share of one chain", *(f"{max(r[f'{t}_{k}'] for r in scan for t in ('heisenberg', 'dressed')):.3f}" for k in ("rhat", "share")))
    print("Within the error bar if only one displacement per distance is used:", shell_choice())

    print("On-site product: measured {:.4f}, with virtual hops {:.4f}".format(source("on_site")[0]["value"], virtual_hops(spins(T0))[10, 10]))
    ratio = theories["dressed"] / theories["heisenberg"]
    print("Correlation with virtual hops relative to spins only at 1, sqrt2, 2 and from sqrt8 on:", *(f"{x:.3f}" for x in (*ratio[:3], ratio[4:].min(), ratio[4:].max())), f"(1 - 16 (t/U)^2 = {1 - 16 / U**2:.3f})")

    print("Distances: number, within the error bar, mean absolute difference, mean difference")
    common = np.isfinite(theories["hubbard"])
    for temperature in compare.TEMPERATURES:
        for theory, y in predictions(d2, temperature).items():
            print(f"  T/t = {temperature} {theory}: all {{}} {{}} {{:.4f}} {{:+.4f}}; published distances {{}} {{}} {{:.4f}} {{:+.4f}}".format(*score(y, value, error), *score(y[common], value[common], error[common])))
    cold = published(0)
    print("  T = 0 hubbard: {} {} {:.4f} {:+.4f}".format(*score(np.array([cold.get(k, np.nan) for k in d2]), value, error)))
    print("With virtual hops for other U/t:", *(f"{u}: {score(staggered(virtual_hops(spins(T0), u), d2), value, error)[1]}" for u in (8.0, 8.1, 8.5)))
    print("Mean difference with virtual hops up to 3 sites, from 3 to 6 and beyond 6:",
          *(f"{(theories['dressed'] - value)[(d > a) & (d <= b)].mean():+.4f}" for a, b in ((0, 3), (3, 5.9), (5.9, 9))))

    outer, inner = common & (d2 >= 50) & (d2 <= 72), common & (d2 >= 9) & (d2 <= 25)
    print("Mean correlation from sqrt50 to sqrt72 divided by that from 3 to 5 sites: measured", f"{value[outer].mean() / value[inner].mean():.2f};",
          *(f"{theory} {y[outer].mean() / y[inner].mean():.2f}" for theory, y in theories.items()))
    for theory, y in theories.items():
        inside = np.abs(y - value) <= error
        print(f"  {theory} at squared distances:", *(("within", *d2[inside]) if theory == "heisenberg" else ("outside", *d2[~inside & np.isfinite(y)])))

    print("Temperatures from the moment (value, upper and lower end of the error bar):")
    for theory, t in thermometers().items():
        print(f"  {theory}:", *(f"{x:.3f}" for x in t))
    highest = [max(moments(r)[k] for r in scan) for k in (0, 1)]
    print("Largest moment in the scan without and with virtual hops: {:.4f} {:.4f}; at T/t = 0.046: {:.4f} {:.4f}".format(*highest, *moments(next(r for r in scan if r["T"] == T0))))
    print("Moment at T/t = 0.1 and U/t = 8 for 12 x 12 and 16 x 16 sites, open and periodic:",
          *(f"{moment_of(s):.3f}" for s in (published(0.1), published(0.1, "ED7a", 8, 256), published(0.1, "ED7a", 8, 144, "periodic"), published(0.1, "ED7a", 8, 256, "periodic"))))

    print("Same setting, T/t = 0.1 and U/t = 8. d2, spins only, virtual hops, simulation with periodic and with open boundaries on 16 x 16 sites")
    squares, y = curves()
    for k, row in zip(squares, zip(*y.values())):
        if k in (1, 2, 4, 5, 8, 9, 16, 25, 36, 64, 80):
            print(f"  {k:.0f}:", *(f"{x:.4f}" for x in row))
    near = squares <= 9
    for name in ("periodic", "open"):
        gap = (y[name] - y["dressed"])[near]
        print(f"  {name} minus virtual hops up to three sites: {gap.min():.3f} to {gap.max():.3f}")
    print("  effect of the lattice size 512 -> 2,048 spins at d2 = 9, 25, 80:", *(f"{size_effect(0.1, k):+.4f}" for k in (9, 25, 80)))
    for sites in (144, 256):
        for change, count, scores in edge(sites):
            print(f"  edge of {sites} sites: nearest neighbours {change:+.4f}, of {count} distances", *(f"{a} -> {b} ({nearest:+.1f} error bars)" for a, b, nearest in scores))
    warm, strong = published(0.1), published(0.1, "ED7b", 9)
    cold9 = published(0, "ED7b", 9)
    print("  U/t = 9 minus U/t = 8, times 0.3, at T = 0 and T/t = 0.1: largest", *(f"{0.3 * max(abs(a[k] - b[k]) for k in a):.4f}" for a, b in ((cold9, cold), (strong, warm))))

    print("Structure factor at (pi, pi): measured {:.2f}".format(source("peak")[0]["value"]), end="")
    cut = np.array([r["value"] for r in source("cut")])
    for theory, c in (("spins only", spins(T0)), ("virtual hops", virtual_hops(spins(T0)))):
        peak, line = structure_factor(c)
        print(f"; {theory} {peak:.2f}, mean absolute difference along the cut {np.abs(line - cut).mean():.2f}", end="")
    print()


if __name__ == "__main__":
    main()
