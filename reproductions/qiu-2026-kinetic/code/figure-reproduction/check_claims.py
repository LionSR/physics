"""Recompute the numbers of the report from the tables in data/ and compare them with the printed ones.

usage: check_claims.py

Every line below quotes the report, README.md or AGENTS.md. The check fails if the text has changed, if a calculated value does
not round to the number in braces, or if a statement in words leaves the limits that are printed with it.
"""
import io
import sys
from contextlib import redirect_stdout

import numpy as np

import checks
import compare
from common import Claims, read
from compare import PANELS, SIDES
from table01_deviations import deviations, lines


def rows_of(rows, panel, theory, side=None):
    out = [r for r in rows if r["observable"].startswith(panel) and r["theory"] == theory]
    return [r for r in out if side is None or compare.side_of(r["doping"]) == side]


def column(rows, name):
    return np.array([r[name] for r in rows])


def main():
    claims = Claims()
    number, words = claims.number, claims.words
    comparison, temperatures = read("comparison.csv"), read("temperatures.csv")
    for line in lines():
        claims.row(line, "Table 1")

    predicted = {t: [r for r in comparison if r["theory"] == t and r["finding"] != "no_prediction"] for t in ("signed", "unsigned")}
    counts = {}
    for theory, rows in predicted.items():
        near = np.abs(column(rows, "residual")) <= 2 * np.hypot(column(rows, "err_lo"), column(rows, "mc_se"))
        counts[theory] = len(rows), sum(r["finding"] == "within" for r in rows), near.sum()
    total, within, near = counts["unsigned"]
    networks = [(abs(r["cylinder"] - r["value"]) / r["err_lo"]) for r in predicted["signed"]]
    number("The tensor network has {25} of the {158} values within the error bar and {56} within twice the error bar.",
           np.sum(np.array(networks) <= 1), len(networks), np.sum(np.array(networks) <= 2))
    number("Of the {158} values that equilibrium predicts, {39} lie within the published error bar and {85} within two combined standard errors. "
           "For the mixture these numbers are {7} and {17} of {192}.", *counts["signed"], within, near, total)
    ratios = [signed / error for _, error, signed, *_ in deviations().values() if np.isfinite(signed)]
    for extreme in (min, max):
        words("on average the deviations are two to four times the error bars", 1.75, extreme(ratios), 4.25)

    far = rows_of(comparison, "2C", "signed", "doublon")
    doping, value = column(far, "doping"), column(far, "prediction")
    k = np.argmax(value < 0)
    words("the correlation changes sign on the doublon side, at the measured doping", 0.12, np.interp(0, -value[k - 1:k + 1], doping[k - 1:k + 1]), 0.14)
    across = {s: rows_of(comparison, "3E", "signed", s) for s in SIDES}
    words("The spins on opposite sides of a dopant (3E) are antiparallel.", -1, max(column(r, "prediction").max() for r in across.values()), 0)
    diagonal = [r for r in rows_of(comparison, "2B", "signed") if abs(r["doping"]) > 0.15]
    excess = [np.mean(column(diagonal, k) - column(diagonal, "value")) for k in ("prediction", "cylinder")]
    words("It is too high in equilibrium, and in the published tensor network by the same amount.", 0.8, excess[0] / excess[1], 1.2)

    hole, pair = across["hole"], rows_of(comparison, "4D", "signed", "hole")
    *far, near = sorted(column(hole, "value") / column(hole, "prediction"))
    words("the measured correlation is about twice the calculated one", 1.8, np.mean(far), 2.2)
    words("next to half filling the ratio is still larger", 2.2, near, 10)
    number("({1.7} to {2.1} times, and more than five times in the bin next to half filling)", far[0], far[-1])
    square = [r["residual"] for r in rows_of(comparison, "3C", "signed", "hole") if -0.2 < r["doping"] < -0.08]
    words("the square bond (3C) is less antiparallel than in equilibrium at intermediate doping", -1, max(square), 0)
    words("The bond between two diagonal holes (4D) is also more antiparallel in the experiment.", 0, min(column(pair, "residual")), 1)
    words("on the hole side the experiment is warmer", 0.25, column(pair, "T").min(), 0.5)
    points, every, published = checks.points_of_fits(), compare.all_points(), read("tensor_network.csv")
    _, name, density, _ = PANELS["4D"]
    cold = compare.fits_of(points, name, density)["hole"](column(pair, "doping"), 0.25)[0]
    words("At the temperature of the published curve our calculation passes through the same points.", 0,
          np.mean(np.abs(cold - column(pair, "value")) / column(pair, "err_lo")), 1.5)
    share = {r["doping"]: -(r["recombination"] + r["fidelity"]) / r["residual"] for r in hole}
    words("both together explain about half of the deviation across a hole near half filling", 0.4, np.mean([x for d, x in share.items() if d > -0.1]), 0.6)
    words("and a quarter or less beyond a doping of 0.1", 0, max(x for d, x in share.items() if d < -0.1), 0.27)

    tables = {"signed": compare.asymmetry(comparison), "unsigned": compare.asymmetry(comparison, "unsigned")}
    differences = {"signed": [r["prediction"] / r["value"] for r in tables["signed"]], "cylinder": [r["cylinder"] / r["value"] for r in tables["signed"]],
                   "unsigned": [r["prediction"] / r["value"] for r in tables["unsigned"]]}
    words("All three theories have the measured sign in every panel and at every doping", 0, min(map(min, differences.values())), 10)
    words("whose difference across a dopant is almost zero", 0, max(abs(r["prediction"]) for r in tables["unsigned"] if r["observable"].startswith("3E")), 0.005)
    size = {p: [x for r, x in zip(tables["signed"], differences["signed"]) if r["observable"].startswith(p)] for p in PANELS}
    words("a difference that is too large for three of the four quantities around a single dopant (3C, 3E, 3F)", 1,
          min(x for p in ("3C", "3E", "3F") for x in size[p][:2]), 10)
    words("a difference that is too large for three of the four quantities around a single dopant (3C, 3E, 3F)", 0, max(size["3D"][:2]), 1)
    words("For the bond between two diagonal dopants (4D) it is too small at all dopings.", 0, max(size["4D"]), 1)

    middle = min(rows_of(comparison, "2A", "unsigned"), key=lambda r: abs(r["doping"]))
    words("At half filling it gives half of the measured correlation between neighbours.", 0.45, middle["prediction"] / middle["value"], 0.55)
    words("The antiparallel spins across a dopant are absent", -0.002, column(rows_of(comparison, "3E", "unsigned"), "prediction").min(), 1)

    settings = zip(*(sorted(rows_of(comparison, p, "signed"), key=lambda r: r["doping"]) for p in ("2A", "2B")), strict=True)
    combined = [near["value"] + diagonal["value"] / 2 for near, diagonal in settings if abs(near["doping"]) < 0.025]
    for text in (r"C^{(2)}(1)+\tfrac12\thinspace C^{(2)}(\sqrt2)\ge-0.187.", "Near half filling the measured correlations violate this inequality."):
        words(text, -1, max(combined), -0.187)

    d, ours, theirs = (column(temperatures, k) for k in ("doping", "T", "published"))
    words("For holes, both give the same temperatures", 0, np.abs(ours - theirs)[d < 0].max(), 0.01)
    words("by about half at the largest dopings", 1.4, np.mean((ours / theirs)[d > 0.25]), 1.6)
    for extreme in (min, max):
        words("For doublons beyond a doping of 0.2 it is 40 to 60% higher", 1.35, extreme((ours / theirs)[d > 0.2]), 1.65)
    words("the atoms become warmer away from half filling on both sides", 1.5, min(ours[0], ours[-1]) / ours[np.argmin(abs(d))], 3)
    x = d[d > 0.03]
    sides = [np.mean(np.interp(-x, d, T) - np.interp(x, d, T)) for T in (ours, theirs)]
    words("the two sides differ less than in the paper", 0, sides[0] / sides[1], 0.9)

    exact = read("exact.csv")
    pulls = (column(exact, "extrapolated") - column(exact, "exact")) / column(exact, "error")
    number("with a chi-square of {1.1} per value for {264} values", np.mean(pulls**2), len(pulls))
    table = checks.table_of([r for r in comparison if r["theory"] == "signed"])
    with redirect_stdout(io.StringIO()):
        others, largest, change = checks.monte_carlo(points, every), checks.cylinder(points, published), checks.choices(points, table)
    number("with a chi-square of {1.3} per value for {93} values", np.mean(np.square(others)), len(others))
    number("it agrees with our fit within {0.008} for panels 2B, 2C, 3C and 3D. The largest differences in the other panels are "
           "{0.013} (2A) and {0.012} (3E) for doublons, {0.023} (4C) and {0.018} (4D) for holes, and {0.14} for the ratio in 3F.",
           max(largest[p] for p in ("2B", "2C", "3C", "3D")), *(largest[p] for p in ("2A", "3E", "4C", "4D", "3F")))
    words("change by less than 0.3 error bars in the median", 0, change, 0.3)
    outside = checks.extrapolated(every, [(r["doping"], r["T"]) for r in temperatures])
    number("For {12} of the {34} settings the change from 6 × 6 to 8 × 8 sites is therefore extrapolated", len(outside), len(temperatures))
    plan = read("plan.csv")
    T = sorted({1 / r["beta"] for r in plan})
    words("eight temperatures from $T=0.2t$ to $0.5t$", 8, len(T), 8)
    number("eight temperatures from $T={0.2}t$ to ${0.5}t$", T[0], T[-1])

    print("Not recomputed here: the effect of equal weights for the four boundary conditions, which needs the raw samples.")
    return claims.finish()


if __name__ == "__main__":
    sys.exit(main())
