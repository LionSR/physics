r"""Check the calculations against each other and against the published Monte Carlo, and test the assumptions of the comparison.

usage: checks.py

The program prints the numbers of `supplementary/checks.md` and `supplementary/panels.md`. It reads the tables in
data/ and solves three small problems from scratch: one and two atoms on the twelve
sites, and twelve spins with Heisenberg exchange. The numbers for the mixtures of
Gaussian states come from `bound.py`.
"""
import re
from functools import cache
from itertools import combinations

import numpy as np

from common import read
from compare import METHODS, SITES, THEORIES, at_doping, average, traces
from fig01_temperature import published_fit
from fig02_cell import STEPS, common_neighbours, site
from measurements import FIRST_LINES

U = 6.5
"""Interaction in units of the hopping."""
HALF_FILLED, STRONG, WARM, EXTRAPOLATED = 0.03, 0.19, 0.5, 0.25
"""Largest doping near half filling, smallest strong doping, the temperature that separates cold from warm, and the lowest
temperature of the published Monte Carlo with dopants."""
DIAGONALS = (1, 1), (1, -1), (-1, 1), (-1, -1)


@cache
def values():
    """Columns of `comparison.csv` for the 238 measurements, the prediction of every theory and the published fit."""
    rows = read("comparison.csv")
    first = [r for r in rows if r["theory"] == "ed"]
    out = {k: np.array([r[k] for r in first]) for k in ("T", "delta", "value", "err_lo", "row")}
    out["distance"] = np.array([1 if r["observable"].startswith("Axial") else 2 for r in first])
    fit = published_fit()
    out["published"] = np.array([fit[T, d][0] for T, d in zip(out["T"], out["distance"])])
    return out | {k: np.array([r["prediction"] for r in rows if r["theory"] == k]) for k in THEORIES}


def scores(prediction, reference, error=None):
    """Mean absolute and mean signed difference, and the number of values within the error bars."""
    change = prediction - reference
    return abs(change).mean(), change.mean(), None if error is None else int((abs(change) <= error).sum())


def paper_figure(d):
    """Rows of a table with the staggered correlation at one distance for the data sets of Fig. 2a of the paper, measured and calculated."""
    v = values()
    for first in FIRST_LINES:
        k = np.flatnonzero(v["row"] == first + d - 1)[0]
        measured, *calculated = ((-1) ** d * v[name][k] for name in ("value", "published", *THEORIES))
        numbers = [f"{measured:.4f}({1e4 * v['err_lo'][k]:.0f})", *(f"{x:.4f}" for x in calculated)]
        yield f"| {v['T'][k]:.3f} | " + " | ".join([f"{v['delta'][k]:+.3f}", *numbers]).replace("-", "−") + " |"


def by_doping(d):
    """Rows of a table with the mean measured staggered correlation at one distance and the mean differences of all calculations, for steps of 5% in the doping."""
    v = values()
    step = np.rint(abs(v["delta"]) / 0.05).astype(int)
    for k in range(7):
        here = (v["distance"] == d) & (step == k)
        numbers = [(-1) ** d * np.mean(x[here]) for x in (v["value"], *(v[theory] - v["value"] for theory in ("published", *THEORIES)))]
        yield f"| {5 * k}% | {sum(here)} | " + " | ".join(re.sub(r"[+-](0\.000)", r"\1", f"{x:+.3f}") for x in numbers).replace("-", "−") + " |"


def displacement(x, y):
    """Matrix with the entry one for every pair of sites that differ by this displacement."""
    cells = {site(a, b): (a, b) for a in range(SITES) for b in range(SITES)}
    places = sorted(cells)
    return np.array([[site(cells[p][0] + x, cells[p][1] + y) == q for q in places] for p in places], float)


HOPS = sum(displacement(*s) for s in STEPS)
PAIRS = HOPS / 4, sum(displacement(*d) for d in DIAGONALS) / 4
"""The four hops from every site, and the averages over the nearest and the diagonal neighbours."""


def few_atoms():
    """Largest differences between the stored traces and an independent calculation for one and two atoms."""
    T, log_z, stored = traces()
    level, orbital = np.linalg.eigh(-HOPS)
    one = np.log(2 * np.exp(-level / T[:, None]).sum(1))
    pairs = list(combinations(range(SITES), 2))
    parallel = np.array([level[a] + level[b] for a, b in pairs])
    found = np.array([orbital[i, a] * orbital[j, b] - orbital[i, b] * orbital[j, a] for a, b in pairs for i, j in pairs]).reshape(len(pairs), -1) ** 2
    identity = np.eye(SITES)
    opposite, state = np.linalg.eigh(U * np.diag(identity.ravel()) - np.kron(HOPS, identity) - np.kron(identity, HOPS))
    two = []
    for t in T:
        same, other = np.exp(-parallel / t), np.exp(-opposite / t)
        Z = 2 * same.sum() + other.sum()
        density = (state**2 @ other).reshape(SITES, SITES)
        probability = same @ found
        correlations = [(4 * sum(p * m[i, j] for p, (i, j) in zip(probability, pairs)) - 2 * (density * m).sum()) / SITES / Z for m in PAIRS]
        two.append([np.log(Z), *correlations])
    two = np.array(two)
    return {m: (abs(log_z[k, :, 1] - one).max(), abs(log_z[k, :, 2] - two[:, 0]).max(), abs(stored[k, :, 2] - two[:, 1:]).max()) for k, m in enumerate(METHODS)}


def reflection():
    """Largest differences between N and 24 - N atoms, which are equal up to a shift of the energy, for the correlations and log Z."""
    T, log_z, stored = traces()
    shifted = log_z + U * np.arange(2 * SITES + 1) / T[:, None] / 2
    return {m: (abs(stored[k] - stored[k, :, ::-1]).max(), abs(shifted[k] - shifted[k, :, ::-1]).max()) for k, m in enumerate(METHODS)}


def spins_only(temperatures=(0.47, 0.5, 1.0, 2.0, 4.0)):
    """Correlations along both diagonals for spins with Heisenberg exchange J on the twelve sites, at temperatures in units of J."""
    bonds, total = [(i, j) for i, j in combinations(range(SITES), 2) if HOPS[i, j]], np.zeros((len(temperatures), 3))
    for up in range(SITES // 2 + 1):
        spin = np.array([[1 if i in c else -1 for i in range(SITES)] for c in combinations(range(SITES), up)])
        order = {tuple(s): k for k, s in enumerate(spin.tolist())}
        H = np.zeros((len(spin),) * 2)
        for i, j in bonds:
            swapped = spin.copy()
            swapped[:, [i, j]] = spin[:, [j, i]]
            H[[order[tuple(s)] for s in swapped.tolist()], range(len(spin))] += 0.5
        level, state = np.linalg.eigh(H)
        products = [((spin @ displacement(*d)) * spin).mean(1) for d in ((1, 1), (1, -1))]
        for row, t in zip(total, temperatures):
            p = state**2 @ np.exp(-(level + len(bonds) / 2) / t) * (1 if 2 * up == SITES else 2)
            row += p.sum(), *(p @ x for x in products)
    return {t: tuple(row[1:] / row[0]) for t, row in zip(temperatures, total)}


def both_sides():
    """Published Monte Carlo at sqrt(2), continued from smaller distances as in the figures, minus the same from larger distances."""
    line = {(r["T"], round(10 * r["x"])): r["qmc"] for r in read("published_fit.csv")}
    return np.array([value - (line[T, 15] - (15 - 200**0.5) * (line[T, 16] - line[T, 15])) for (T, d), (value, _) in published_fit().items() if d == 2])


def small_lattice():
    """Mean exact result on twelve sites and mean published Monte Carlo at both distances, for three ranges of doping."""
    v, out = values(), {}
    for low, high in ((0, HALF_FILLED), (HALF_FILLED, 0.14), (0.14, 0.31)):
        here = (abs(v["delta"]) >= low) & (abs(v["delta"]) < high)
        out[low, high] = [[v[k][here & (v["distance"] == d)].mean() for k in ("ed", "published")] for d in (1, 2)]
    return out


def excess_by_temperature(low=HALF_FILLED, high=0.14, edges=(0, 0.27, 0.4, 0.5, 0.65, 2)):
    """Mean exact result divided by the mean published Monte Carlo on the diagonal, for a range of doping in intervals of T/t."""
    v = values()
    here = (v["distance"] == 2) & (abs(v["delta"]) >= low) & (abs(v["delta"]) < high)
    parts = [here & (v["T"] >= a) & (v["T"] < b) for a, b in zip(edges, edges[1:])]
    return [(a, b, sum(p), v["ed"][p].mean() / v["published"][p].mean()) for a, b, p in zip(edges, edges[1:], parts)]


def strong_doping():
    """Published Monte Carlo minus experiment on the diagonal at strong doping, and the same in units of the combined error."""
    v, fit = values(), published_fit()
    here = (v["distance"] == 2) & (abs(v["delta"]) > STRONG)
    change = (v["published"] - v["value"])[here]
    return change, change / np.hypot(v["err_lo"][here], [fit[T, 2][1] for T in v["T"][here]])


def own_temperature(theory):
    """Rows (T, doping, own T, diagonal at own T, measured diagonal, error) if a theory reads T from the measured nearest neighbours.

    The own temperature is nan if the correlation does not become strong enough above the lowest temperature of the table."""
    v, out = values(), []
    nearest, diagonal = (np.flatnonzero(v["distance"] == d) for d in (1, 2))
    for a, b in zip(nearest, diagonal):
        T, curves = at_doping(v["delta"][a])
        one, two = curves[theory].T
        own = np.interp(v["value"][a], one, T, left=np.nan, right=np.nan)
        out.append((v["T"][a], v["delta"][a], own, np.interp(own, T, two), v["value"][b], v["err_lo"][b]))
    return np.array(out).T


def parameter_errors():
    """Changes of the exact result by the published error of the temperature, and by an average over a doping interval of 5%."""
    v, (T, log_z, stored) = values(), traces()
    spread, k = {(r["T"], r["d2"]): r["err_T"] for r in read("measurements.csv")}, METHODS.index("ed")
    warmer = []
    for t, x, d, value in zip(v["T"], v["delta"], v["distance"], v["ed"]):
        line = at_doping(x)[1]["ed"][:, d - 1]
        warmer.append(max(abs(np.interp(t + s * spread[t, d], T, line) - value) for s in (-1, 1)))
    rows, every = np.searchsorted(T, v["T"]), []
    for step in (np.arange(10) - 4.5) / 200:
        every.append(average(log_z[k, rows], stored[k, rows], SITES * (1 + v["delta"] + step))[0][np.arange(len(rows)), v["distance"] - 1])
    return np.array(warmer), np.mean(every, 0) - v["ed"]


def main():
    v = values()
    one, two = (v["distance"] == d for d in (1, 2))
    near = abs(v["delta"]) < HALF_FILLED

    print("The tables below have the columns experiment, published Monte Carlo, " + ", ".join(THEORIES.values()) + ".")
    for d, label in ((1, "nearest neighbours"), (2, "diagonal neighbours")):
        print(f"Fig. 2a of the paper, {label}: T/t, doping, staggered correlations", *paper_figure(d), sep="\n    ")
        print(f"All data sets, {label}: doping, number, mean staggered correlation, mean differences to the experiment", *by_doping(d), sep="\n    ")
    for m, (single, pair, correlation) in few_atoms().items():
        print(f"Few atoms, {THEORIES[m]}: largest error of log Z {single:.1e} for one atom and {pair:.1e} for two, of the correlations for two {correlation:.1e}")
    for m, (correlation, weight) in reflection().items():
        print(f"N against 24 - N atoms, {THEORIES[m]}: largest difference of the correlations {correlation:.2e}, of log Z {weight:.2e}")

    for label, here in (("nearest neighbours", one), ("diagonal neighbours", two)):
        print(f"Error bars, {label}: median {np.median(v['err_lo'][here]):.4f}")
        size, shift, within = scores(v["published"][here], v["value"][here], v["err_lo"][here])
        print(f"Published Monte Carlo minus experiment, {label}: mean absolute {size:.4f}, mean {shift:+.4f}, {within} of {sum(here)} within the error bars")
    print(f"Published Monte Carlo at the distance sqrt(2) from both sides: mean difference {abs(both_sides()).mean():.4f}, largest {abs(both_sides()).max():.4f}")
    cold = v["T"][one] < EXTRAPOLATED
    print(f"Extrapolated temperatures: {sum(cold)} data sets below T/t = {EXTRAPOLATED}, smallest doping {abs(v['delta'][one][cold]).min():.3f}")

    for (low, high), both in small_lattice().items():
        print(f"Mean exact result and mean published Monte Carlo, doping {low} to {high}:",
              "; ".join(f"{label} {ours:+.4f} and {theirs:+.4f}, ratio {ours / theirs:.2f}" for label, (ours, theirs) in zip(("nearest", "diagonal"), both)))
    print("Exact result over published Monte Carlo on the diagonal, doping 0.03 to 0.14:",
          "; ".join(f"T/t {a} to {b} {ratio:.2f} ({n} data sets)" for a, b, n, ratio in excess_by_temperature()))
    here = near & two & (v["T"] > 0.44)
    print("The same for the data sets near half filling above T/t = 0.44:",
          ", ".join(f"{ratio:.2f} at {T:.3f}" for T, ratio in sorted(zip(v["T"][here], (v["ed"] / v["published"])[here]))))
    change, pulls = strong_doping()
    warm = v["T"][two & (abs(v["delta"]) > STRONG)] > WARM
    print(f"Published Monte Carlo minus experiment, diagonal at dopings above {STRONG}: mean {change.mean():+.4f}, {pulls.mean():.1f} combined errors on average, "
          f"positive in {sum(change > 0)} of {len(change)} data sets, mean {change[~warm].mean():+.4f} below and {change[warm].mean():+.4f} above T/t = {WARM}")
    excess = v["ed"] - v["value"]
    print(f"Diagonal near half filling, exact against experiment: stronger in {sum(excess[near & two] > 0)} of {sum(near & two)} data sets, "
          f"outside the error bar in {sum(excess[near & two] > v['err_lo'][near & two])}, mean ratio {np.mean((v['ed'] / v['value'])[near & two]):.2f}")
    print("Common nearest neighbours of diagonal neighbours:", ", ".join(f"{d} {common_neighbours(*d)}" for d in DIAGONALS[:2]))
    for t, (few, many) in spins_only().items():
        print(f"Spins with Heisenberg exchange, T/J = {t}: {few:.4f} along (1,1), {many:.4f} along (1,-1), ratio {many / few:.2f}")

    for theory in THEORIES:
        T, doping, own, diagonal, value, error = own_temperature(theory)
        here, solved = abs(doping) < HALF_FILLED, np.isfinite(own)
        ratio = (own / T)[here & (T < WARM)]
        print(f"Own temperature, {THEORIES[theory]}: none for {sum(~solved)} of {len(T)} data sets. Near half filling and T/t < {WARM} it is {ratio.mean():.2f} times "
              f"the published one ({ratio.min():.2f} to {ratio.max():.2f}, {len(ratio)} data sets). Near half filling the diagonal is then stronger than measured in "
              f"{sum((diagonal > value)[here])} of {sum(here)}, by a factor {np.mean((diagonal / value)[here]):.2f}. Within the error bar in {sum(abs(diagonal - value)[solved] <= error[solved])} of all {sum(solved)}")

    for label, here in ((f"T/t < {WARM}", v["T"] < WARM), (f"T/t > {WARM}", v["T"] > WARM)):
        print(f"Mean absolute deviation from the exact result, {label}, {sum(here) // 2} data sets:",
              ", ".join(f"{THEORIES[k]} {scores(v[k][here], v['ed'][here])[0]:.4f}" for k in THEORIES if k != "ed"))
    warmer, averaged = parameter_errors()
    for label, here in (("nearest neighbours", one), ("diagonal neighbours", two)):
        size, _, within = scores((v["ed"] + averaged)[here], v["value"][here], v["err_lo"][here])
        print(f"Parameters, exact result for {label}: the error of T changes it by {np.median((warmer / v['err_lo'])[here]):.1f} error bars in the median and {warmer[here].max():.3f} at most. "
              f"The average over a doping interval changes it by {abs(averaged[here]).max():.3f} at most, the mean absolute deviation to {size:.4f} and the number within the error bars to {within}")


if __name__ == "__main__":
    main()
