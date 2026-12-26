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
import ising_magnet
from common import Claims, read
from compare import HEXAGON, MAPS, PARAMETERS, THEORIES, Z, measured_map, structure_factors
from fig01_bonds import bond_averages
from table01_deviations import deviations, lines


def column(rows, name):
    return np.array([r[name] for r in rows])


def parameter(value, error):
    """A parameter with its error in units of the last digit, as in Table 2."""
    digits = 4 if error < 0.001 else 2 if error < 0.1 else 1
    return f"{value:.{digits}f}({error * 10**digits:.0f})"


def quiet(check):
    """Result of a function of checks.py without its printed lines."""
    with redirect_stdout(io.StringIO()):
        return check()


def signs_and_patterns(claims):
    """Position of the changes of sign, and what the signs and the counts mean."""
    number, words = claims.number, claims.words
    zeros = quiet(checks.sign_changes)
    diagonal = bond_averages(THEORIES[0])[1, 1]
    words("On the nearly square lattice, the spins at the two ends of the diagonal are parallel. On the nearly triangular lattice they are antiparallel.",
          0, min(diagonal[0]["value"], -diagonal[-1]["value"]), 1)
    interval, = [(before["tp"], after["tp"]) for before, after in zip(diagonal, diagonal[1:]) if before["value"] * after["value"] < 0]
    number("In the experiment it lies between $t'/t={0.57}$ and {0.75}", *interval)
    for zero in zeros[1, 1][2:]:
        words("both versions of the mixture place it in the same interval", 0.57, zero, 0.75)
        words("changes its sign between $t'/t=0.57$ and 0.75 in the experiment and in both versions of the mixture", 0.57, zero, 0.75)
    number("A classical magnet at zero temperature would change the sign only at {0.84}.", 2**-0.25)
    for zero in (zeros[2, 1][0], *zeros[2, 1][2:]):
        words("The correlation at the displacement (2,1) also changes its sign between these two lattices, in the experiment and in the theory.", 0.57, zero, 0.75)
    ring = [measured_map(MAPS[-1])[d][0] for d in ((1, 0), (0, 1), (1, 1))]
    words("a ring of six antiparallel neighbours on the triangular one", -1, max(ring), 0)

    clear, *right = quiet(checks.signs)
    count = quiet(checks.counts)
    total = count["values"]
    number("the maps contain {64} measured values. Of these, {34} exceed two error bars", total, clear)
    number("Without the axial neighbours, which set the temperature, {34} values of the maps exceed two error bars.", clear)
    for text in ("both versions of the mixture have the right sign for all of them", "Both versions of the mixture have the right sign for all of them"):
        words(text, clear, min(right), clear)
    number("In the maps these are {17} of {64} values for the fixed spin axis and {32} for the averaged mixture.", count["fixed axis"], total, count["averaged"])
    number("because zero correlation everywhere would reach {24}.", count["no correlation"])
    number("Zero correlation everywhere would reach {24} of {64} values in the maps, more than the mixture with a fixed axis.", count["no correlation"], total)


def strength(claims):
    """Size of the correlations of neighbours and their decay."""
    words = claims.words
    fixed, averaged = ([r["prediction"] / r["value"] for r in bond_averages(t)[1, 0]] for t in THEORIES)
    words("too strong by half on the nearly square lattice", 1.4, fixed[0], 1.6)
    words("almost right on the nearly triangular one", 0.95, fixed[-1], 1.05)
    for extreme in (min, max):
        words("The averaged mixture gives about half of the measured value on all five lattices.", 0.4, extreme(averaged), 0.6)
        words("the correlation of axial neighbours is about half of the measured one on all five lattices", 0.4, extreme(averaged), 0.6)
    size, with_axis, average = np.array([[row[2], row[3], row[5]] for name, row in deviations().items() if name.startswith("Map")]).T
    for deviation in with_axis[1:]:
        words("On the other three maps the deviation is about ten times smaller.", 8, with_axis[0] / deviation, 12)
    words("The deviation is therefore largest on the first lattice.", 0, max(with_axis[1:]), with_axis[0])
    exchange = [4 / (U * T) for U, T in PARAMETERS.values()]
    words("the other lattices are also warmer in units of the exchange energy", 0, max(exchange[1:]) / exchange[0], 0.99)
    words("With a fixed spin axis the mean deviation on the nearly square lattice is about twice as large as the correlations themselves.", 1.8, with_axis[0] / size[0], 2.2)
    for ratio in (with_axis / size)[2:]:
        words("on the last two lattices the deviation is still about as large as they are", 0.9, ratio, 1.2)
    words("the mean deviation is as large as the correlations themselves or larger on three of the four maps", 3, sum(with_axis >= size), 3)
    lower = np.delete(average / with_axis, 1)
    words("On three of the four maps its deviation is about half as large or smaller", 0, max(lower), 0.55)
    words("its deviation is about half as large as that with a fixed axis, or smaller, on three of the four maps", 0, max(lower), 0.55)
    words("on the map at $t'/t=0.57$ both are about equal", 0.9, (average / with_axis)[1], 1.1)
    words("For the other pairs this version is on average closer to the experiment.", 0, average.sum() / with_axis.sum(), 0.5)
    decay = quiet(checks.decay)
    ratio = {t: {square: row[k] / row[0] for square, row in decay.items()} for k, t in ((2, "fixed"), (3, "averaged"))}
    words("they decay too slowly with the distance", 2, ratio["fixed"][18] / ratio["fixed"][1], 10)
    words("On the first lattice it gives half of the measured correlation for axial neighbours", 0.45, ratio["averaged"][1], 0.55)
    words("but from a distance of three sites on it is stronger than the experiment", 1, min(v for square, v in ratio["averaged"].items() if square >= 9), 3)
    return averaged[0]


def magnet(claims):
    """The Ising magnet that is fitted to the mixture, and the two estimates that rest on it."""
    number, words = claims.number, claims.words
    fits = ising_magnet.fits()
    factors = [factor for factor, *_ in fits.values()]
    first = MAPS[0]
    number("An Ising magnet with an exchange energy {13} to {22}% below $4t^2/U$", 100 * (1 - max(factors)), 100 * (1 - min(factors)))
    for text in ("reproduces all correlations of the mixture within 0.007", "reproduces the correlations of the mixture with a fixed axis within 0.007"):
        words(text, 0, max(worst for _, worst, _ in fits.values()), 0.007)
    number("For the first lattice this happens at $T={0.20}t$, not far below the temperature of the experiment, ${0.26}t$.",
           ising_magnet.ordering_temperature(first, factors[0]), PARAMETERS[first][1])
    single = [ising_magnet.singly_occupied(tp) ** 2 for tp in PARAMETERS]
    number("the squared fraction of singly occupied sites in the mixture, {0.83} to {0.89}", min(single), max(single))
    small, large = ising_magnet.excess(factors[0])
    for text in ("about a third of this deviation comes from the small periodic lattice", "On the nearly square lattice about a third of this deviation comes from the small periodic lattice"):
        words(text, 0.28, 1 - large / small, 0.38)
    large = ising_magnet.large_lattice(factors[0])
    words("An estimate with the Ising magnet attributes this excess to the small periodic lattice", 0, max(large[d][3] / large[d][0] for d in ((3, 0), (3, 3))), 1)
    words("little for neighbours and by up to a factor of two at the largest distances of Fig. 2", 1, large[1, 0][2] / large[1, 0][3], 1.05)
    words("little for neighbours and by up to a factor of two at the largest distances of Fig. 2", 1.8, max(row[2] / row[3] for row in large.values()), 2.1)
    words("the periodic boundaries matter only for the nearly square lattice", 0, max(ising_magnet.larger_torus(tp, fits[tp][0]) for tp in PARAMETERS if tp != first), 0.006)
    change = np.array([ising_magnet.calibration(tp, fits[tp][0])[0] for tp in PARAMETERS])
    fixed, averaged = (np.abs(column(bond_averages(t)[1, 0], "residual")) for t in THEORIES)
    words("their uncertainties are far too small to explain the deviation of the averaged mixture for axial neighbours", 0, max(change / 3 / averaged), 0.2)
    for extreme in (min, max):
        words("With a fixed spin axis they reach at most about half of the deviation on the first four lattices.", 0.35, extreme((change / fixed)[:4]), 0.6)


def momentum(claims, axial_ratio):
    """Structure factor."""
    number, words = claims.number, claims.words
    whole, common = quiet(checks.structure)
    first, last = structure_factors()
    experiment, fixed, averaged, *_ = whole[first, "M"]
    words("the peak of the first lattice is more than twice as high as measured", 2, fixed / experiment, 3)
    words("The peak of the structure factor on the nearly square lattice is more than twice as high as measured", 2, fixed / experiment, 3)
    low = 100 * (1 - averaged / experiment), 100 * (1 - axial_ratio)
    number("In the averaged mixture it is only {12}% too low, although the correlation of axial neighbours is {47}% too weak.", *low)
    number("In the averaged mixture it is only {12}% too low on the nearly square lattice, although the correlation of axial neighbours is {47}% too weak.", *low)
    words("The averaged mixture has more than twice the measured value on both lattices", 2, min(whole[tp, "Gamma"][2] / whole[tp, "Gamma"][0] for tp in (first, last)), 3)
    closer = [row[version] / row["simulation"] for row in quiet(checks.curves).values() for version in ("fixed axis", "averaged")]
    for text in ("follows the measured structure factor much more closely", "The simulation still follows the whole curve closely", "follows the measured structure factor closely",
                 "follows it much more closely than the mixture", "The two versions of the mixture deviate about three to eight times as much."):
        words(text, 2.5, min(closer), 3.5)
        words(text, 7.5, max(closer), 8.5)
    for count in quiet(checks.outside_the_band).values():
        words("although not within the error bars everywhere", 1, count, len(Z))
    share = quiet(checks.calibrated_part)
    words("On the last lattice this is a weaker test, because most of the peak there comes from the site itself and its axial neighbours.", 1.5, share[last] / share[first], 3)
    words("because most of the peak there comes from the site itself and its axial neighbours", 0.5, share[last], 1)
    for tp in (first, last):
        peak, *_, low, high, _ = whole[tp, "largest"]
        for text in ("At the peaks the simulation deviates by about 5%", "with deviations of about 5% at the peaks"):
            words(text, 0.04, abs((low + high) / 2 / peak - 1), 0.06)
        value, *_, low, high, error = whole[tp, "Gamma"]
        words("at zero momentum (Γ) it agrees within the error bars", 0, max(low - value, value - high, 0) / error, 1)
    points = quiet(checks.published_points).values()
    sentence = ("We obtain the published points and error bars from the maps if the sum contains all displacements with components up to 8 on the first lattice "
                "and only distances below 5 on the last, and if it leaves out all values smaller than about two thirds of their error bars.")
    words(sentence, 0, max(row[2] for row in points), 1e-4)
    for ratio in (ratio for row in points for ratio in row[3:5]):
        words(sentence, 0.996, ratio, 1.004)
    number("With all values the points change by at most {0.05}.", max(row[-1] for row in points))
    curves = {tp: (measured[0], *(theories[t][0] for t in THEORIES)) for tp, (measured, theories) in structure_factors().items()}
    for curve in curves[first]:
        words("The nearly square lattice has one peak at the point M", 0.5, Z[np.argmax(curve)], 0.5)
    for curve in curves[last]:
        for half, corner in ((slice(0, 17), 1 / 3), (slice(16, 33), 2 / 3)):
            words("The nearly triangular lattice has two lower peaks at K and K′", 0, abs(Z[half][np.argmax(curve[half])] - corner), 1.5 / 32)
    experiment, fixed, averaged = common[first]["M"]
    words("the peak of the first lattice remains twice as high with a fixed spin axis", 1.9, fixed / experiment, 2.3)
    number("With the same {37} displacements for the experiment and the theory", len(HEXAGON))
    number("the averaged mixture remains {12}% too low", 100 * (1 - averaged / experiment))
    words("Its value at Γ remains too high on all four lattices.", 1.5, min(row["Gamma"][2] / row["Gamma"][0] for row in common.values()), 5)


def data_and_chains(claims):
    """Parameters, chains, and differences between the two measured tables."""
    number, words = claims.number, claims.words
    for tp, values in PARAMETERS.items():
        claims.row("| " + " | ".join(parameter(*pair) for pair in zip((tp, *values), ising_magnet.ERRORS[tp])) + " |", "Table 2")
    rows = read("comparison.csv")
    rhat, ratio = quiet(checks.statistics)
    number("Each lattice has {24} independent chains", max(column(rows, "chains")))
    words("Chains with ordered and random starts agree.", 1, rhat, 1.01)
    number("The statistical error is at most {0.59} of the experimental one", ratio)
    words("so no comparison is inconclusive", 0, sum(r["finding"] == "inconclusive" for r in rows), 0)
    number("The same bond can differ between them by up to {0.012}", quiet(checks.two_panels)[0])
    margins = [min(min(axes) - fixed, averaged - max(axes)) for *axes, fixed, averaged in quiet(checks.two_axes).values()]
    words("the correlations measured along the two axes of the lattice both lie between those of the two versions of the mixture", 0, min(margins), 1)


def main():
    claims = Claims()
    for line in lines():
        claims.row(line, "Table 1")
    signs_and_patterns(claims)
    axial_ratio = strength(claims)
    magnet(claims)
    momentum(claims, axial_ratio)
    data_and_chains(claims)
    print("Not recomputed here: the tests of the time step and of the version of the library, which need gaussianx, and numbers quoted from the paper.")
    return claims.finish()


if __name__ == "__main__":
    sys.exit(main())
