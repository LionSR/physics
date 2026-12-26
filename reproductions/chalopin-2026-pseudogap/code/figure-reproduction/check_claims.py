"""Recompute the numbers of the report from the tables in data/ and compare them with the printed ones.

usage: check_claims.py

Every line below quotes the report, README.md or AGENTS.md. The check fails if the text has changed, if a calculated value does
not round to the number in braces, or if a statement in words leaves the limits that are printed with it.
"""
import sys

import numpy as np

import bound
import checks
from common import Claims, read
from compare import SITES, THEORIES, at_doping
from fig01_temperature import DOPINGS
from fig02_cell import SHOWN, common_neighbours, site
from table01_deviations import deviations, lines

NEAREST, DIAGONAL = 1, 2


def main():
    claims = Claims()
    number, words = claims.number, claims.words
    v = checks.values()
    one, two = (v["distance"] == d for d in (NEAREST, DIAGONAL))
    half, cold = abs(v["delta"]) < checks.HALF_FILLED, v["T"] < checks.WARM
    for line in lines():
        claims.row(line, "Table 1")
    from_exact, from_experiment = {}, {}
    for pair, theory, exact, experiment in deviations():
        d = NEAREST if pair == "Nearest neighbours" else DIAGONAL
        from_exact[d, theory], from_experiment[d, theory] = exact[:2], experiment[:2]
    approximations = [t for t in THEORIES if t != "ed"]
    error = {(t, warm): checks.scores(v[t][here], v["ed"][here])[0] for t in approximations for warm, here in ((False, cold), (True, ~cold))}

    number("sort them into {119} data sets", sum(one))
    number("compared with the same {238} values", len(v["T"]))
    number("in a homogeneous region of {145} sites", len(bound.region()[0]))
    published = {d: checks.scores(v["published"][here], v["value"][here])[0] for d, here in ((1, one), (2, two))}
    number("The published Monte Carlo deviates by {0.003} and {0.006}, but it was fitted to these values", published[1], published[2])
    number("whose median is {0.007} for nearest and {0.004} for diagonal neighbours", *(np.median(v["err_lo"][here]) for here in (one, two)))
    extrapolated = v["T"][one] < checks.EXTRAPOLATED
    number("For the {17} data sets with $T\\lt t/4$", sum(extrapolated))
    words("all of them doped", 0.01, abs(v["delta"][one][extrapolated]).min(), 1)

    def mean_ratio(top, bottom, here):
        return v[top][here].mean() / v[bottom][here].mean()

    def exact_over_measured(exact):
        """Mean ratios near half filling for both distances, and for nearest neighbours at the dopings 10 and 20%."""
        parts = one & half, two & half, one & (abs(abs(v["delta"]) - 0.1) < 0.025), one & (abs(abs(v["delta"]) - 0.2) < 0.025)
        return np.array([np.mean((exact / v["value"])[k]) for k in parts])

    follows, excess, tenth, sixth = exact_over_measured(v["ed"])
    words("Near half filling, twelve sites describe nearest neighbours", 0.95, follows, 1.05)
    words("but they overestimate the correlation of diagonal neighbours by about half", 1.4, excess, 1.65)
    words("At half filling the exact solution (thick line) follows the measured correlation of nearest neighbours.", 0,
          max(abs(v["ed"] - v["value"])[one & (abs(v["delta"]) < DOPINGS[0.0])]), 0.025)
    words("With 10% doping it is weaker than measured by somewhat less than a tenth", 0.07, 1 - tenth, 0.1)
    words("and with 20% by about a sixth", 0.13, 1 - sixth, 0.2)
    words("The diagonal correlation near half filling is too strong by about half.", 1.4, mean_ratio("ed", "value", two & half), 1.65)
    words("because the published calculation on larger lattices does not have it", 0.95, mean_ratio("published", "value", two & half), 1.05)
    own = {t: checks.own_temperature(t) for t in THEORIES}
    here = abs(own["ed"][1]) < checks.HALF_FILLED
    diagonal = {t: (x[3] / x[4])[here] for t, x in own.items()}
    words("The line of the exact solution lies above all measured points", 1.1, diagonal["ed"].min(), 3)
    words("On a large lattice they share two.", 2, common_neighbours(1, 1, lambda *r: r), 2)
    words("along one of its two diagonals they share four", 4, max(common_neighbours(1, 1), common_neighbours(1, -1)), 4)
    words("so the average is three instead of two", 3, (common_neighbours(1, 1) + common_neighbours(1, -1)) / 2, 3)
    stronger = {T: many / few for T, (few, many) in checks.spins_only().items()}
    words("At high temperature the correlation along the diagonal with four shared neighbours is almost twice the other one", 1.8, stronger[4.0], 2)
    words("At low temperature it is only about a fifth stronger", 0.15, stronger[0.5] - 1, 0.25)
    growing = [ratio - 1 for *_, ratio in checks.excess_by_temperature()]
    words("For dopings of 3 to 14% it grows from about 40% at the lowest temperatures", 0.35, growing[0], 0.45)
    words("to more than 70% at the highest", 0.7, growing[-1], 0.8)
    words("it grows", 0, np.diff(growing).min(), 1)
    words("for data sets within 1% of the doping above the panel", 0, max(DOPINGS.values()), 0.01)
    curves = at_doping(0.0)[1]
    words("At half filling two of the approximations leave the panels at low temperature.", 2, sum(curves[t][:, 0].min() < -0.62 and curves[t][:, 1].max() > 0.58 for t in THEORIES), 2)

    change, _ = checks.strong_doping()
    number("In {24} of {25} data sets the measured value then lies below the published Monte Carlo, by {0.01} on average.", sum(change > 0), len(change), change.mean())
    size = abs(v["delta"])
    words("the correlation is weak and changes sign", 0, v["value"][two & (size > 0.125) & (size < 0.175)].mean(), 0.03)
    words("the correlation is weak and changes sign", -0.03, v["value"][two & (size > 0.225)].mean(), 0)

    words("Above a temperature of about half the hopping it differs from the exact solution by about 0.01 on average.", 0.005, error["tdvp", True], 0.015)
    words("both correlations become far too strong near half filling", 1.5, min((v["tdvp"] / v["ed"])[half & (v["T"] < 0.3)]), 3)
    words("Along it they are better at high temperature", 0, error["real20", True] / error["tdvp", True], 0.7)
    words("but hardly at low temperature", 0.85, error["real20", False] / error["tdvp", False], 1)
    others = min(error[t, False] for t in ("real20", "tdvp"))
    words("it reduces the average error by a factor of more than ten", 10, others / error["exchange", False], 100)
    doped = cold & (size > 0.14)
    words("and by less at strong doping", 1, min(checks.scores(v[t][doped], v["ed"][doped])[0] for t in ("real20", "tdvp")) / checks.scores(v["exchange"][doped], v["ed"][doped])[0], 10)
    words("only superpositions with a definite total spin stay close to the exact solution at low temperature", 0, error["exchange", False], 0.01)
    words("The closest to the exact solution at low temperature.", 0, error["exchange", False] / others, 1)
    number("The largest differences are {0.014} for nearest and {0.026} for diagonal neighbours.", *(abs(v["exchange"] - v["ed"])[k].max() for k in (one, two)))
    words("Close to the exact solution above a temperature of about half the hopping, but only along the spin axis of the first arrangement.", 0, error["real20", True], 0.01)
    words("Below, the order is far too strong near half filling.", 1.5, min((v["real20"] / v["ed"])[half & (v["T"] < 0.3)]), 3)
    words("The errors are slightly larger on average", 1, max(from_exact[d, "tdvp"][0] / from_exact[d, "real20"][0] for d in (1, 2)), 1.2)
    words("and almost twice as large at high temperature", 1.7, error["tdvp", True] / error["real20", True], 2)

    words("the spin-projected superpositions are closer to the experiment than the exact solution", 0, from_experiment[2, "exchange"][0] / from_experiment[2, "ed"][0], 0.9)
    words("The small lattice makes the correlation too strong", 0, from_experiment[2, "ed"][1], 1)
    words("the approximation makes it weaker", -1, from_exact[2, "exchange"][1], 0)
    words("For nearest neighbours the exact solution is closer to the experiment.", 0, from_experiment[1, "ed"][0] / from_experiment[1, "exchange"][0], 0.9)
    grid = np.linspace(0.1, 0.25, 16)
    line = np.array([np.interp(grid, np.sort(-curves[t][:, 0]), np.sort(curves[t][:, 1])) for t in THEORIES])
    words("The lines of all four calculations lie close together in Fig. 2b.", 0, np.ptp(line, axis=0).max(), 0.035)
    words("single determinants would look almost as good as the exact solution near half filling", 1, diagonal["tdvp"].mean() / diagonal["ed"].mean(), 1.15)
    colder = here & (own["tdvp"][0] < checks.WARM)
    words("Their temperature would be too high, by about 40% on average for the colder data sets.", 1.35, np.mean((own["tdvp"][2] / own["tdvp"][0])[colder]), 1.5)

    table = read("bounds.csv")
    below = [r for r in table if r["below_bound"] == "True"]
    number("In {21} of them it lies below the limit even if all error bars are used in favour of the mixture.", bound.below(table))
    number("Violated by the measurement itself in {21} data sets near half filling and at low temperature.", len(below))
    words("Their dopings are below 8%", 0.07, max(abs(r["delta"]) for r in below), 0.08)
    number("their temperatures are up to {0.4} times the hopping", max(r["T"] for r in below))
    words("Near half filling and at low temperature, the measured correlations cannot come from a mixture of states", 1,
          np.mean([r["below_bound"] == "True" for r in table if abs(r["delta"]) < checks.HALF_FILLED and r["T"] < 0.41]), 1)
    shown = {r["d2"]: r for r in read("measurements.csv") if r["T"] == SHOWN}
    words("fall off quickly with distance (Fig. 2a)", 0, shown[4]["ssFlip"] / shown[1]["ssFlip"], 0.4)
    number("is a mixture of Gaussian states and has $B=-{0.32}$, just above the limit", -bound.antiferromagnet())
    number("is not such a mixture and has $B=-{0.61}$", -bound.singlets()[2])
    words("Random Gaussian states on two and three sites obey the inequality behind the limit.", 0, min(bound.random_states(), bound.random_states(3, 200)), 1)
    number("Without this correction {13} data sets stay below the limit.", bound.below(table, 1, bound.FIDELITY**2))

    words("an independent program gives the stored weights and correlations up to rounding errors", 0, max(checks.few_atoms()["ed"]), 1e-12)
    words("their correlations obey this symmetry within $10^{-6}$", 0, checks.reflection()["tdvp"][0], 1e-6)
    warmer, averaged = checks.parameter_errors()
    words("change the exact correlations by less than half an error bar in the median", 0, max(np.median((warmer / v["err_lo"])[k]) for k in (one, two)), 0.5)
    words("An average over this interval hardly changes the comparison of the exact solution with the experiment.", 0,
          abs(exact_over_measured(v["ed"] + averaged) - exact_over_measured(v["ed"])).max(), 0.05)
    distances = [min(a * a + b * b for a in range(-SITES, SITES) for b in range(-SITES, SITES) if site(a, b) == site(x, y)) for x in range(SITES) for y in range(SITES)]
    words("The largest distance on this lattice is $\\sqrt5$", 5, max(distances), 5)
    words("whereas the measured correlations extend over several sites", 3, min(r["ssFlip"] / r["err_ssFlip"] for d2, r in shown.items() if d2 <= 25), 100)

    number("The mean deviation of the spin-projected superpositions from the exact solution is {0.0073} for nearest and {0.0099} for diagonal neighbours.",
           *(from_exact[d, "exchange"][0] for d in (1, 2)))
    rest = [from_exact[d, t][0] for d in (1, 2) for t in ("real20", "tdvp")]
    number("The other two approximations deviate by {0.06} to {0.09}", min(rest), max(rest))
    words("almost entirely at temperatures below half the hopping", 0.9, min(error[t, False] * sum(cold) / (error[t, False] * sum(cold) + error[t, True] * sum(~cold)) for t in ("real20", "tdvp")), 1)
    words("Above it all three deviate by about 0.01 or less on average", 0, max(error[t, True] for t in approximations), 0.012)
    words("and the real-time superpositions are the best", 0, error["real20", True] / min(error[t, True] for t in ("exchange", "tdvp")), 0.9)
    number("closer to the experiment than the exact solution, {0.0171} against {0.0246}", *(from_experiment[2, t][0] for t in ("exchange", "ed")))
    number("lies below the published Monte Carlo in {24} of {25} data sets, by {0.01} on average", sum(change > 0), len(change), change.mean())

    print("Not recomputed here: the costs in AGENTS.md, and the numbers about the experiment and its Monte Carlo that are quoted from the paper.")
    return claims.finish()


if __name__ == "__main__":
    sys.exit(main())
