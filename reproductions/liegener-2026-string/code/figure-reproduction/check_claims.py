"""Recompute the numbers of the report from data/ and, where a check needs it, from the model.

usage: check_claims.py

The check fails if the text has changed, if a value does not round to the number in braces, or if a statement in words leaves
the limits that are printed with it.
"""
import sys

import numpy as np
from scipy.optimize import brentq

from common import FULL, ROOT, Claims, read
from fig01_sweep import curve, points
from fig02_transition import change
from table01_scores import COUPLINGS, lines, predict

sys.path.insert(0, str(ROOT / "code/src"))
from model import Model, link, spin  # noqa: E402
from z2 import Z2  # noqa: E402

def main():
    claims = Claims()
    number, words = claims.number, claims.words
    g_main, g_weak = COUPLINGS[1.14], COUPLINGS[0.737]
    models = {n: Model(int(n)) for n in (1.0, 8.0, FULL)}
    table = {(r["twice_largest_spin"], r["g"]): r for r in read("transitions.csv")}
    at = {n: next(r for (k, g), r in table.items() if k == n and abs(g - g_main) < 1e-5) for n in (1.0, 2.0, 3.0, 8.0, FULL)}
    half, full = at[1.0], at[FULL]

    # The model of the experiment
    worst = 0
    # Without the jump of the ground state at the crossing, whose position is checked separately
    for r in read("published_exact.csv"):
        if abs(r["m"] / models[1.0].crossing(COUPLINGS[r["coupling"]]) - 1) > 0.01:
            worst = max(worst, abs(predict(models[1.0], r) - r["value"]))
    words("agree with our calculation within 0.0001", 0, worst, 1e-4)
    number("The string breaks at the masses {0.369} and {0.882} for the two couplings", *(models[1.0].crossing(g) for g in (g_main, g_weak)))
    number("There are {9} states with $j\\leq1/2$, as in the paper, and {119} with $j\\leq6$.", models[1.0].size, models[FULL].size)
    number("its 1.14 stands for {1.138} and its 0.737 for {0.7368}", g_main, g_weak)

    for line in lines():
        claims.row(line)
    m, value, error = points("magnetic")
    curve_half = np.array([models[1.0].ground(g_main, x)["magnetic"] for x in m])
    broken = np.sort(((value - curve_half) / error)[:3])
    number("by {2.2} to {3.3} error bars at the three points", broken[0], broken[2])
    number("the measured size falls by {42}% between neighbouring points", 100 * (1 - value[3] / value[2]))

    # The transition
    number("the string breaks at the mass {0.075} instead of {0.369}", full["breaking_mass"], half["breaking_mass"])
    words("With the cutoff both are 0.369 at $g=1.14$.", 0, abs(half["breaking_mass"] - half["crossing_mass"]), 1e-6)
    number("In the full theory the levels cross at {0.066}, where the density jumps from {0.98} to {0.54}. It then falls smoothly and passes 1/2 at {0.075}.",
           full["crossing_mass"], full["density_odd"], full["density_even"], full["breaking_mass"])
    masses = points("magnetic")[0]
    words("All ten measured masses are larger than both", full["breaking_mass"], min(masses), 1)
    words("All ten measured masses", 10, len(masses), 10)
    words("In the full theory the string is therefore broken at none of them", 0, max(models[FULL].ground(g_main, x)["density"] for x in masses), 0.5)
    words("the experiment finds a broken string at three", 3, (points("density")[1] > 0.5).sum(), 3)
    number("the magnetic energy is −{2.05} in the full theory and −{0.77} with the cutoff", -curve(FULL, "magnetic")[1][-1], -curve(1.0, "magnetic")[1][-1])
    breaking = lambda n, g: next(r["breaking_mass"] for (k, x), r in table.items() if k == n and abs(x - g) < 1e-3)
    excess = lambda g: breaking(1, g) / breaking(FULL, g) - 1
    number("is {14}% too large at $g=1.76$ and {5}% too large at $g=2$", 100 * excess(1.7575), 100 * excess(2.0))
    number("{5}% in the mass at which the string breaks at $g=2$", 100 * excess(2.0))

    # The signature
    number("falls by {45}% at the crossing in the model of the experiment. It falls by {10}% with $j\\leq1$ and by {3}% in the full theory",
           *(-100 * change(at[n]) for n in (1.0, 2.0, FULL)))
    number("it shrinks by {45}% with the cutoff and by {3}% without it", -100 * change(half), -100 * change(full))
    number("falls by {45}% at the crossing in the model of the experiment and by {3}% in the full theory", -100 * change(half), -100 * change(full))
    number("is {3}% instead of {45}%", -100 * change(full), -100 * change(half))
    number("far from the crossing it is {12}% larger than on the side of the broken string", 100 * (curve(FULL, "plaquette")[1][-1] / full["plaquette_odd"] - 1))

    def step(model):
        """Coupling at which the plaquette is the same on both sides of the crossing."""
        plaquette = lambda g, side: model.lowest(g, model.crossing(g), side)["plaquette"]
        return brentq(lambda g: plaquette(g, "even") - plaquette(g, "odd"), 1.1, 1.5)

    number("**Above $g={1.21}$ the sign is reversed.**", step(models[FULL]))
    number("With $j\\leq1/2$ this happens above $g={1.38}$.", step(models[1.0]))
    for n in (8.0, FULL):
        gap = lambda g, model=models[n]: model.lowest(g, 0, "even")["energy"] - model.lowest(g, 0, "odd")["energy"]
        number("**From $g=0.5$ to {1.02} there is no level crossing at positive mass.**", brentq(gap, 1.0, 1.1))
        weak = [r for (k, g), r in table.items() if k == n and 0.5 <= g < 1.02]
        words("there is no level crossing at positive mass", 0,
              sum(not np.isnan(r["crossing_mass"]) for r in weak), 0)
        # `crossing` compares only the two ends of the range of masses and misses an even number of crossings.
        words("the density changes smoothly, without a jump", 1,
              np.mean([models[n].ground(g, m)["sector"] == "even" for g in (0.5, 0.7, 0.9, 1.0) for m in np.geomspace(1e-3, 30, 40)]), 1)
    words("With $j\\leq1/2$ the crossing exists at all these couplings", 0,
          sum(np.isnan(r["crossing_mass"]) for (k, g), r in table.items() if k == 1 and 0.5 <= g < 1.02), 0)

    # Z2
    z2 = Z2()
    words("We use the six states", 6, z2.size, 6)
    percent = lambda x: f"{'+' if x > 0 else '−'}{abs(100 * x):.1f}%"
    pairs = {}
    for r in read("z2.csv"):
        pairs[r["twice_largest_spin"], round(r["g"], 2)] = r
        su2, abelian = (r[f"{n}_magnetic_even"] / r[f"{n}_magnetic_odd"] - 1 for n in ("su2", "z2"))
        limit = "$j\\leq1/2$" if r["twice_largest_spin"] == 1 else "full"
        claims.row(f"| {r['g']:.2f} | {limit} | {r['crossing_mass']:.3f} | {percent(su2)} | {percent(abelian)} | {r['su2_density_even']:.2f} | {r['z2_density_even']:.0f} |")
    number("the magnetic energy goes from −{1.32} to −{2.00}", *(-pairs[1.0, 1.14][f"z2_magnetic_{side}"] for side in ("odd", "even")))
    words("so there are no particles at all above the crossing", 0, abs(z2.hopping @ z2.sectors["even"]).max(), 1e-12)
    number("With the cutoff this gives a density of only {0.11}, and the nearest measured value, {0.09} with an error of {0.06}, cannot be told from zero.",
           half["density_even"], points("density")[1][3], points("density")[2][3])
    number("the density of particles is {0.54} in the full theory, {0.11} with the cutoff", full["density_even"], half["density_even"])
    number("In the full theory the density of particles is {0.54} at $g=1.14$.", full["density_even"])
    mesons = points("mesons")
    number("Its first two points above the crossing are {2.1} and {2.6} error bars above zero", *(mesons[1] / mesons[2])[3:5])
    number("the density of the full theory is still {0.40}", models[FULL].ground(g_main, masses[0])["density"])
    number("falls from {0.62} at $g=1.10$ to {0.32} at $g=1.30$", *(pairs[FULL, g]["su2_density_even"] for g in (1.1, 1.3)))
    apart = [g for (n, g), r in table.items() if n == FULL and 1.03 < g < 1.9 and abs(r["breaking_mass"] - r["crossing_mass"]) > 1e-6]
    words("The mass with $\\rho=1/2$ differs from it at the calculated couplings from $g=1.04$ to 1.16 in the full theory", 1.04, min(apart), 1.04)
    words("The mass with $\\rho=1/2$ differs from it at the calculated couplings from $g=1.04$ to 1.16 in the full theory", 1.16, max(apart), 1.16)

    # Checks
    words("the level crossing at $g=1.14$ is the same to six digits", 0, abs(at[8.0]["crossing_mass"] / full["crossing_mass"] - 1), 1e-6)
    words("At $g=0.5$ the mass with $\\rho=1/2$ still changes by 0.0001.", 0.00005, abs(table[8.0, 0.5]["breaking_mass"] - table[FULL, 0.5]["breaking_mass"]), 0.00015)
    words("because $j\\leq4$ gives a crossing there that $j\\leq6$ removes", 0, models[8.0].crossing(0.45), 1)
    words("because $j\\leq4$ gives a crossing there that $j\\leq6$ removes", 1, models[FULL].crossing(0.45) is None, 1)
    U, left, right, _ = link(5)
    S, inner = spin(2), slice(0, 55)  # j <= 2, away from the cutoff j <= 5/2
    error = max(
        max(abs(left[v] @ U[a, b] - U[a, b] @ left[v] + sum(S[v][a, c] * U[c, b] for c in range(2))).max(),
            abs(right[v] @ U[a, b] - U[a, b] @ right[v] - sum(U[a, c] * S[v][c, b] for c in range(2))).max())
        for v in range(3) for a in range(2) for b in range(2))
    words("The generators of the links obey their commutation relations with $U$", 0, error, 1e-12)
    unit = max(abs(sum(U[a, c] @ U[b, c].T for c in range(2)) - (a == b) * np.eye(U.shape[-1]))[:, inner].max() for a in range(2) for b in range(2))
    words("$UU^\\dagger=1$ holds away from the cutoff", 0, unit, 1e-12)
    g, spins = 1.0, np.arange(13) / 2
    chain = np.diag(g**2 * spins * (spins + 1)) - 2 / g**2 * (np.eye(13, k=1) + np.eye(13, k=-1))
    free = models[FULL].sectors["odd"]
    H = g**2 / 2 * models[FULL].electric - 2 / g**2 * models[FULL].trace + 5 * models[FULL].difference @ models[FULL].difference
    energy = np.linalg.eigvalsh(free.conj().T @ H @ free)[0]
    words("agrees with that of a chain of flux loops to 12 digits", 0, abs(energy / np.linalg.eigvalsh(chain)[0] - 1), 1e-12)
    return claims.finish()


if __name__ == "__main__":
    sys.exit(main())
