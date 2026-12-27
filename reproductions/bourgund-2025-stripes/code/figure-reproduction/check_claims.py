"""Recompute the numbers of the report from the tables in data/ and compare them with the printed ones.

usage: check_claims.py

Every line below quotes the report, README.md, AGENTS.md, the files in supplementary/, data/README.md or the README.md of this folder. The check fails if
the text has changed, if a calculated value does not round to the number in braces, or if a statement in words leaves the limits that are printed with it.
Differences to the experiment are counted in units of their error, positive if the experiment shows more, so a reversed statement fails.
"""
import json
import sys

import numpy as np

import checks
from checks import OFFSET, RAMP, U, couplings
from common import ROOT, Claims, read
from compare import (AGAINST_DOPING, CLOUD, COVERED, CUTS, DISPLACED, DOPING, DOUBLES, FAR, LOSS, PLACES, REPULSION, SIMULATED, THEORIES, at, between_groups, column, difference,
                     differences, far_chains, formed, hole_numbers, images_taken, kinds, mean_of, mean_spins, measured, network, overlap, points, predictions, preparation,
                     simulation, spin_ratio, wide_runs)

BETA = {0.40: 2.5, 0.33: 3.0}          # temperature and inverse temperature of the tensor network
RANDOM, LIKE_HOLES, HALF, ALL = PLACES
NEAR, DIAGONAL, TWO, THREE = AGAINST_DOPING


def main():
    claims = Claims()
    for name in ("supplementary/details.md", "supplementary/checks.md", "data/README.md", "code/figure-reproduction/README.md"):
        claims.text += " " + " ".join((ROOT / name).read_text(encoding="utf-8").split())
    number, words = claims.number, claims.words

    def each(text, low, values, high):
        """The same limits hold for the smallest and the largest value."""
        words(text, low, min(values), high)
        words(text, low, max(values), high)

    def quoted(text, good=True):
        """The sentence occurs, and a condition holds."""
        claims.report(text in claims.text and good, text, "quoted")

    for function in checks.TABLES:
        for line in function():
            claims.row(line, function.__name__)
    dopings = measured("2c", NEAR)[0]
    six = dopings[dopings > COVERED]
    mean = {(p, d, m, b): difference(d, m, b, **image) for p, image in PLACES.items() for d in AGAINST_DOPING for m, b in THEORIES}
    excess = {key: -value / error for key, (value, error) in mean.items()}          # measurement minus prediction in units of the error
    over = lambda d, model="exchange", place=RANDOM: [excess[place, d, model, b] for b in BETA.values()]
    simulated = {(p, d): checks.placed_simulation(d, p) for p in PLACES for d in SIMULATED}
    above = {key: (value - found) / error for key, (_, value, found, error) in simulated.items()}          # published simulation in the image minus measurement

    # The experiment
    far = np.concatenate([measured("2c", d)[:, measured("2c", d)[0] > 0.17][1] for d in (TWO, THREE)])
    each("The authors found positive values between neighbouring chains, and at dopings of 17% and more also two and three chains apart.", 0, [*far, *measured("2c", NEAR)[1]], 1)
    words("The experiment shows a positive one at dopings of 17% and more.", 0, min(far), 1)
    words("An image shows which of about 110 sites are empty.", 105, CLOUD, 115)
    words("about two thirds of the repulsion $U$ between two atoms on the same site", 0.63, OFFSET / U, 0.7)
    for text in ("They write that its trend is qualitatively comparable with the data between neighbouring chains and on the diagonal, but not two chains apart.",
                 "They attribute the differences to the small lattice and to the model of the simulation, in which no site can hold two atoms.",
                 "As further possible reasons they name a weak hopping over two chains, which the simulation leaves out, and the distribution of the holes over the chains.",
                 "attribute it to the small lattice and to the model of the simulation, and name further possible reasons"):
        quoted(text)
    for text in ("The authors already point out that their simulation does not reproduce the correlation two chains apart.",
                 "Two chains apart it gives no attraction, while the experiment shows one, as its authors point out.",
                 "they already note that their simulation does not reproduce the correlation two chains apart"):
        words(text, 2.5, -above[RANDOM, TWO], 4)
    quoted("The temperatures are $T=0.40t_x$ and $0.33t_x$", [f"{1 / b:.2f}" for b in BETA.values()] == ["0.40", "0.33"])
    quoted("The authors determined $0.3(1)t_x$ and $0.4(1)t_x$ from the spins along and across the chains.")
    quoted("The authors determined $t_x=163(10)$ Hz, $t_y=253(13)$ Hz, $U=4.4(1)$ kHz and $\\Delta=0.65(5)U$", U == 4.4 and OFFSET == 0.65 * U)

    # Not every empty site is a hole
    others, factors = zip(*(checks.mixture(round(x * CLOUD))[1:] for x in dopings), strict=True)
    lost = [checks.mixture(round(x * CLOUD), 0.0)[1] for x in dopings]
    counted, = (r["value"] for r in read("published_figures.csv") if r["quantity"] == "doubly occupied sites")
    number("which happens to {4.2}% of the atoms in this apparatus", 100 * LOSS)
    number("In addition, {2.3}(4)% of the sites hold two atoms.", 100 * counted)
    number("The published share is {2.3}(4)%.", 100 * DOUBLES)
    for text in ("The lost atoms make up almost a fifth of the empty sites.", "Lost atoms make up almost a fifth of the empty sites in the images."):
        each(text, 0.18, lost, 0.2)
    frozen_pairs = {(r["model"], r["stage"]): r["doubles"] for r in read("freezing.csv") if r["lattice"] == "3 x 3"}
    end_pairs, *left_pairs = (frozen_pairs["complete", s] for s in ("end of the ramp", "frozen linearly", "frozen exponentially"))
    number("only {5}% to {22}% of the virtual hops are left", 100 * left_pairs[1] / end_pairs, 100 * left_pairs[0] / end_pairs)
    number("{1.2}% of the sites hold two atoms at the end of the ramp. After the freezing it is {0.3}% for a linear ramp of the depths and {0.1}% for an exponential one, "
           "which is {22}% and {5}% of the first value.", 100 * end_pairs, *(100 * v for v in left_pairs), *(100 * v / end_pairs for v in left_pairs))
    chain = {p: [at(DOPING, "1,0", m, b, **image)[0] for m, b in THEORIES] for p, image in PLACES.items()}
    along = measured("2b", (1, 0))[1, 0]
    words("All calculated values are stronger than the measured one, and those with random places come closest to it", 0, along - max(sum(chain.values(), [])), 0.1)
    for text in ("All calculated values are stronger than the measured one, and those with random places come closest to it",
                 "this one gives the best agreement for the repulsion along the chains",
                 "The measured repulsion of holes in the same chain is closest to the calculation with random places, which we use unless stated otherwise."):
        words(text, 0.01, min(a - b for p in (LIKE_HOLES, HALF, ALL) for a, b in zip(chain[RANDOM], chain[p], strict=True)), 0.1)
    shares = [v for b in BETA.values() for v in checks.large_share(DOPING, b)]
    counted_error, = (r["error"] for r in read("published_figures.csv") if r["quantity"] == "doubly occupied sites")
    quoted("The published data limit them, but do not fix them.")
    quoted("The published data do not decide between them")
    quoted("Where these additional empty sites are has not been published.")
    quoted("doubly occupied sites appeared mainly on the leg with the lower potential, and the empty sites that belong to them on the other leg")
    for text in ("the virtual hops put two atoms on about 2% of the sites of a large lattice", "For one bond per site, as in a large lattice, this means about 2%"):
        each(text, 0.017, shares, 0.021)
    for text in ("in agreement with the published share", "in agreement with the published 2.3(4)%"):
        each(text, -1.5, [(v - counted) / counted_error for v in shares], 1.5)
    for text in ("They would put two atoms on at most {0.4}% of the sites.", "For one bond across the chains per site, the larger of the two means {0.4}%."):
        number(text, 100 * max(left_pairs) / checks.BONDS["3 x 3"])
    quoted("The report assumes random places, unless it states otherwise.")
    quoted("The existing images can show where the additional empty sites are")

    # The limit from the mean density
    apart, apart_error = checks.alternation()
    hops = [checks.moved_atoms(v) for v in shares]
    published, published_error = (checks.moved_atoms(v) for v in (counted, counted_error))
    atoms = np.mean([r["atoms"] for r in read("published_density.csv")])
    occupied = 1 - checks.histogram()[0] / CLOUD
    for text in ("If the images showed all of these hops, a lower chain would hold {0.06} to {0.08} more atoms per site than a higher one.",
                 "If all of them were visible, a lower chain would hold {0.06} to {0.08} more atoms per site than a higher one.",
                 "while {0.06} to {0.08} would be expected if all of these hops were visible",
                 "{0.06} to {0.08} expected for all hops"):
        number(text, min(hops), published)
    number("a lower chain would hold {0.061} to {0.072} more atoms per site than a higher one for the shares of the table at a doping of 18%, and {0.080}(14) more for the "
           "published share.", min(hops), max(hops), published)
    number("0.0{14}", 1000 * published_error)
    for text in ("The published map of the density shows a difference of only {0.030}(4) between neighbouring chains.",
                 "The published map of the mean density shows a difference of {0.030}(4) between neighbouring chains.",
                 "The published mean density differs between neighbouring chains by {0.030}(4) atoms per site", "{0.030}(4) atoms per site measured",
                 "differs between neighbouring chains by {0.030}(4). This value is the alternating part next to a smooth profile of second order"):
        number(text, apart)
        words(text.translate({ord(c): None for c in "{}"}), 0.0035, apart_error, 0.0045)
    number("where no difference is expected, the same calculation gives {0.002}(3)", checks.alternation("x")[0])
    words("where no difference is expected, the same calculation gives 0.002(3)", 0.0025, checks.alternation("x")[1], 0.0035)
    for text in ("At most about half of the hops can therefore be visible, unless something else moves atoms into the higher chains.",
                 "At most about half of the virtual hops can therefore be visible.", "but the published mean density allows this for at most about half of the hops",
                 "At most about half of them can therefore be visible, if nothing else moves atoms into the higher chains.",
                 "At most about half of the virtual hops can be visible in the images", "and with half of them, about the most that the mean density allows",
                 "In the third case half of the virtual hops across the chains are visible, about the most that the mean density allows."):
        each(text, 0.3, [apart / v for v in (*hops, published)], 0.55)
    number("at most {38}% of the virtual hops are visible for the published share, and at most {42}% to {49}% for the calculated shares",
           100 * apart / published, 100 * apart / max(hops), 100 * apart / min(hops))
    words("At least about half of the doubly occupied sites must then have another origin, which we do not know.", 0.5, 1 - apart / published, 0.7)
    number("For the potential of the experiment, {96}% of the virtual hops across the chains move an atom from a higher to a lower chain.", 100 * (1 - checks.upward()))
    for text in ("But nearly every one of them moves an atom from a higher to a lower chain.",
                 "A virtual hop across the chains nearly always moves an atom from a higher to a lower chain."):
        quoted(text, checks.upward() < 0.05)
    quoted("bring atoms into the lower chains as well and would only lower the limit")
    quoted("The published mean density limits how many of them can sit next to sites with two atoms, and Table 2 of the report compares three cases within this limit.")
    number("with a resolution of {0.008} from the colour scale", min(np.diff(np.unique([r["atoms"] for r in read("published_density.csv")]))))
    number("The mean of the map is {0.829} atoms per site. In the images {81}% of the sites are occupied and {2.3}(4)% hold two atoms", atoms, 100 * occupied, 100 * counted)
    for text in ("so the map counts both atoms of a doubly occupied site", "The mean of the map supports the second assumption",
                 "that the published density counts both atoms of a doubly occupied site"):
        words(text, 0.7, (atoms - occupied) / counted, 1.3)
    number("The map gives nearly the same value, {0.036}, if the difference is divided by its mean.", apart / atoms)
    words("agrees with `published_density.csv` only if the difference is divided by the mean", 0.9, 0.037 / (apart / atoms), 1.1)
    quoted("The mean density excludes it, as shown below.", published - apart > 3 * np.hypot(published_error, apart_error))
    quoted("They do not contain the effect of the bond dimension")
    quoted("They contain neither the effect of the bond dimension, about 0.005, nor the uncertainty of the third case.")
    number("The small lattices behind it differ between neighbouring chains by up to {0.006}.", np.ptp(list(checks.single_lattices("hopping", 2.5))))
    quoted("The results for $T=0.33t_x$ are in the [details](../supplementary/details.md) and the [checks](../supplementary/checks.md).")
    quoted("whose effect the errors in the tables do not contain")
    quoted("The effect of the bond dimension is known only from a few states, which have more holes or fewer sites.")
    imbalance, = ((r["value"], r["error"]) for r in read("published_figures.csv") if r["quantity"] == "imbalance")
    text = "The offset scan (Fig. S4b of the preprint) gives an imbalance of {0.036}(28) and is too inaccurate to decide."
    number(text, imbalance[0])
    for expected in (0, max(hops) / atoms):
        words(text.replace("{", "").replace("}", ""), 0, abs(expected - imbalance[0]) / imbalance[1], 2)
    quoted("this one gives the best agreement for the repulsion along the chains, but it is not proven")
    words("The repulsion of two holes in the same chain hardly depends on the coupling between the chains.", 0,
          max(abs(1 - at(DOPING, "1,0", "hopping", b)[0] / at(DOPING, "1,0", "exchange", b)[0]) for b in BETA.values()), 0.1)
    number("where the experiment found −{0.255}(11)", -along)
    for text in ("With random places about 30% of the empty sites are not holes", "About 30% of the empty sites are then not holes, and about 40%",
                 "About 30% of the empty sites are then not holes, which leaves about 40%", "The share is nearly the same at all dopings",
                 "about 30% of the empty sites are not holes, at all dopings between 12% and 25%", "these additional empty sites, about three out of ten, are at random places",
                 "About 30% of the empty sites are not holes, and about 40% of a correlation is left"):
        each(text, 0.295, others, 0.335)
    number("30% to 33%, factors {0.44} to {0.37}", max(factors), min(factors))
    for text in ("and about 40% of every correlation is left", "which leaves about 40% of every correlation"):
        each(text, 0.365, factors, 0.445)
    fits = {(m, b): checks.fit(m, b) for m, b in THEORIES}
    number("It would agree with the measured one if {35}% to {38}% of the empty sites were not holes",
           100 * min(f[1] for f in fits.values()), 100 * max(f[1] for f in fits.values()))
    change = max(abs(fits[m, b][2][k][0] - mean[RANDOM, d, m, b][0]) for m, b in THEORIES for k, d in enumerate(AGAINST_DOPING) if d in (TWO, THREE))
    for text in ("the mean differences two and three chains apart change by at most 0.003", "The differences two and three chains apart change by at most 0.003.",
                 "which would not change the conclusions two and three chains apart"):
        words(text, 0, change, 0.0034)
    number("The sampling errors, at most {0.006}, are not shown.",
           max(at(DOPING, name, m, b)[1] for name in (*map(column, CUTS), *(f"far {dx}" for dx in DISPLACED)) for m, b in THEORIES))

    # Between neighbouring chains
    words("The published simulation seems to give an attraction more than four times as strong as the measured one.", 4, simulation(NEAR)[1] / simulated[RANDOM, NEAR][2], 5)
    number("Images with this mean number of holes have a doping of {18.0}%.", 100 * simulation(NEAR)[0])
    number("whose density corresponds to a doping of {18.0}% in the images", 100 * simulation(NEAR)[0])
    number("the simulation then lies above the measured value by {1.4} times the error, and on the diagonal it agrees", above[RANDOM, NEAR])
    number("lies {1.4} times the error above the measured correlation of neighbouring chains and agrees on the diagonal (Table 1)", above[RANDOM, NEAR])
    for text in ("and on the diagonal it agrees", "and agrees on the diagonal (Table 1)"):
        words(text, -1, above[RANDOM, DIAGONAL], 1)
    number("+{0.084} against +{0.069}(10)", *simulated[RANDOM, NEAR][1:3])
    number("−{0.014}(6) and −{0.023}(7), prediction minus measurement", *(-mean[RANDOM, d, "exchange", 2.5][0] for d in (TWO, THREE)))
    for text in ("Comes close to the measured attraction between neighbouring chains",
                 "the published simulation and the tensor network come close to the measured attraction between neighbouring chains",
                 "The published simulation comes close to the experiment between neighbouring chains",
                 "Between neighbouring chains the published simulation comes close to the experiment"):
        words(text, 0, above[RANDOM, NEAR], 2)
    number("If the empty sites of the doubly occupied sites behave like the holes, it lies {1.7} times the error above the measured value, "
           "and if half of the virtual hops are visible, {1.7} times the error below.", above[LIKE_HOLES, NEAR], -above[HALF, NEAR])
    number("it lies {1.7} times the error above or below the measured correlation of neighbouring chains", above[LIKE_HOLES, NEAR])
    quoted("In the other two cases of Table 2 it lies 1.7 times the error above or below", round(-above[HALF, NEAR], 1) == 1.7)
    for text in ("The other two cases shift the simulation, but it stays close to the experiment.",
                 "Within this limit the published simulation comes close to the measured attraction between neighbouring chains."):
        each(text, 0, [abs(above[p, NEAR]) for p in (RANDOM, LIKE_HOLES, HALF)], 2)
    ratio = {p: simulated[p, NEAR][1] / simulated[p, NEAR][2] for p in (HALF, ALL)}
    words("With all of them the published simulation would give only about a third of the measured value", 0.28, ratio[ALL], 0.36)
    words("and with half of them, about the most that the mean density allows, it gives three quarters", 0.72, ratio[HALF], 0.78)
    for text in ("The tensor network with the exchange only gives nearly the same values as the published simulation (Fig. 2a).", "Close to the published simulation."):
        words(text, 0, max(abs(at(DOPING, column(d), "exchange", 2.5)[0] - simulated[RANDOM, d][1]) for d in SIMULATED), 0.01)
    slopes = {(m, b): checks.slope(NEAR, m, b) for m, b in THEORIES}
    bare = {(m, b): checks.slope(NEAR, m, b, by_number=False)[0] for m, b in THEORIES}
    each("In our calculations it also becomes weaker, but almost only because the images are sorted by their number of empty sites.", -0.05,
         [s[0] for s in slopes.values()], -0.015)
    each("In the calculation nearly the whole decrease between neighbouring chains comes from the sorting of the images.", 0.9, [1 - bare[k] / slopes[k][0] for k in slopes], 1.5)
    each("Without it, the attraction would hardly depend on the doping.", -0.01, list(bare.values()), 0.01)
    text = "The measured decrease is stronger than the calculated one, by about one error with the exchange only and by two with the hopping."
    each(text, 0.7, [slopes["exchange", b][1] / slopes["exchange", b][2] for b in BETA.values()], 1.3)
    each(text, 1.9, [slopes["hopping", b][1] / slopes["hopping", b][2] for b in BETA.values()], 2.4)
    for text in ("is weaker and lies on average below the data (Table 2)", "Between neighbouring chains somewhat below the experiment.",
                 "and below them with the hopping over two chains (Table S1)"):
        each(text, 1, over(NEAR, "hopping"), 4)
    each("With the additional empty sites at random places, the tensor network lies above the data between neighbouring chains with the exchange only", -6, over(NEAR), -1)
    each("The uncertainty of the coupling $J_y$ covers both.", 0, [abs(mean[RANDOM, NEAR, m, b][0]) / (0.4 * predictions(six, "0,1", m, b)[0].mean()) for m, b in THEORIES], 1.2)
    each("a change by one error changes the attraction by about 40%", 0.33, [abs(checks.parts(T)[f"$J_y=0.{k}t_x$"][0] - 1) for T in BETA for k in ("40", "79")], 0.45)
    quoted("so we cannot say how much each of them matters")
    quoted("This does not decide between the two models.",
           max(over(NEAR)) < 0 < min(over(NEAR, "hopping"))
           and all(abs(np.divide(*checks.changed(NEAR, "hopping", b, checks.parts(T)["$J_y=0.79t_x$"][0]))) < 2 for T, b in BETA.items()))
    used = [p for p in points() if p[-1]]
    number("The first columns refer to {33} values: the six highest dopings of Fig. 3 at four distances, and the nine other distances of Fig. 2.", len(used))
    words("and the nine other distances of Fig. 2", 9, sum(p[0] == "2b" for p in used), 9)
    words("A correct theory would have about 22 values within the error.", 22, 0.6827 * len(used), 23)
    number("over the six dopings from {15.6}% to {24.8}%", 100 * six[0], 100 * six[-1])
    shared = [overlap(dopings)[k, k + 1] for k in range(len(dopings) - 1)]
    each("Neighbouring dopings have about a third of their images in common.", 0.28, shared, 0.38)
    number("exchange only, neighbouring chains: +{0.013}(6) at random, +{0.037}(7) like the holes, −{0.013}(6) with half of the virtual hops visible",
           *(sign * mean[p, NEAR, "exchange", 2.5][0] for p, sign in ((RANDOM, 1), (LIKE_HOLES, 1), (HALF, -1))))
    shift = excess[HALF, NEAR, "exchange", 2.5] - excess[LIKE_HOLES, NEAR, "exchange", 2.5]
    for text in ("The places of the additional empty sites change the comparison", "the numbers change, above all between neighbouring chains (Table 2)"):
        words(text, 5, shift, 10)
        each(text, 0, [shift - excess[HALF, d, "exchange", 2.5] + excess[LIKE_HOLES, d, "exchange", 2.5] for d in (DIAGONAL, TWO, THREE)], 10)

    # Farther apart
    calculated = np.concatenate([predictions(six, column(d), "exchange", b)[0] for d in (TWO, THREE) for b in BETA.values()])
    for text in ("Two and three chains apart, the calculations with the exchange only give almost no correlation (Fig. 3c and d).",
                 "the experiment shows a positive correlation, and the calculations with the exchange only give almost none"):
        each(text, -0.012, calculated, 0.012)
    for text in ("it exceeds these calculations by about twice the error two chains apart and three times the error three chains apart",
                 "the measured correlations exceed the calculations with the exchange only by about two and three times the statistical error"):
        each(text, 1.7, over(TWO), 2.4)
        each(text, 2.8, over(THREE), 3.4)
    wider = {d: [-mean[RANDOM, d, "exchange", b][0] / np.hypot(mean[RANDOM, d, "exchange", b][1], checks.bond_error()) for b in BETA.values()] for d in (TWO, THREE)}
    for text in ("With it the excess is about 1.5 and 2.5 times the error.",
                 "With the uncertainty from the bond dimension of the tensor network the excess is about 1.5 and 2.5 times the error."):
        each(text, 1.3, wider[TWO], 1.7)
        each(text, 2.4, wider[THREE], 2.6)
    each("and about 2.5 times the error that contains the effect of the bond dimension", 2.4, wider[THREE], 2.6)
    for text in ("adds an uncertainty that is nearly as large", "This is nearly as large as the errors in Tables 2 and S1, which do not contain it."):
        each(text, 0.7, [checks.bond_error() / mean[RANDOM, d, "exchange", b][1] for d in (TWO, THREE) for b in BETA.values()], 1)
    text = "the experiment shows more than the coupling of the spins gives in our calculations, by about two and three times the statistical error if the additional"
    each(text, 1.7, over(TWO), 2.4)
    each(text, 2.8, over(THREE), 3.4)
    text = "Two and three chains apart it stays below the experiment, by about two and three times the statistical error."
    each(text, 1.7, over(TWO), 2.4)
    each(text, 2.8, over(THREE), 3.4)
    for text in ("The excess two and three chains apart is two to three times the statistical error",
                 "Two and three chains apart the experiment shows more than the exchange gives", "Farther apart the experiment shows more than the exchange gives"):
        each(text, 1.7, over(TWO) + over(THREE), 3.4)
    elsewhere = {d: over(d, place=LIKE_HOLES) + over(d, place=HALF) for d in (TWO, THREE)}
    for text in ("In the other two cases of Table 2 the excess is one to three times its statistical error two chains apart, and two to three times three chains apart.",):
        each(text, 0.9, elsewhere[TWO], 3.4)
        each(text, 1.9, elsewhere[THREE], 3.4)
    words("the excess over the calculations with the exchange only is at most about three times its statistical error", 3,
          max(over(TWO) + over(THREE) + elsewhere[TWO] + elsewhere[THREE]), 3.4)
    value, error = between_groups(TWO, simulation(TWO)[0])
    for T, low, high in ((0.25, 0, 1.0), (0.3, 1.5, 10), (0.35, 1.5, 10)):
        words("the correlation two chains apart comes close to the measured one only at $T=0.25t_x$", low, (value - simulation(TWO, temperature=T)[3]) / error, high)
    words("and there the attraction between neighbouring chains is more than twice as strong as measured", 2,
          simulation(NEAR, temperature=0.25)[3] / between_groups(NEAR, DOPING)[0], 2.5)
    colder = [(value - simulation(TWO, temperature=T)[3]) / error for T in (0.3, 0.35)]
    quoted("Colder atoms would hardly explain the excess either, because the attraction between neighbouring chains would then be too strong.",
           min(colder) > 1.5 and simulation(NEAR, temperature=0.25)[3] > 2 * between_groups(NEAR, DOPING)[0])
    quoted("In our calculations, none of the reasons named by the authors explains this excess.", min(over(TWO) + over(TWO, "hopping")) > 1.7)
    quoted("A density that varies from image to image would raise all these values.")
    (same, same_error), *_, (moved, moved_error) = (far_chains(d) for d in checks.GROUPED)
    single = [far_chains((dx,))[0] for dx in DISPLACED]
    for text in ("the measured correlation is largest for holes at the same position along the chains, "
                 "and close to zero on average for displacements of three to six sites",
                 "the correlation of far chains is largest at the same position along the chains, and close to zero on average for displacements of three to six sites (Fig. 2c)"):
        words(text, 0.001, single[0] - max(single[1:]), 0.03)
        words(text, -1, moved / moved_error, 1)
    words("The measured mean is about 0.02 without a displacement", 0.015, single[0], 0.025)
    each("about 0.01 for one to three sites and close to zero beyond", 0.005, single[1:4], 0.015)
    each("about 0.01 for one to three sites and close to zero beyond", -0.005, single[4:], 0.005)
    words("The difference is about twice its error.", 1.8, (same - moved) / np.hypot(same_error, moved_error), 2.5)
    number("+{0.020}(7) at the same position, +{0.002}(4) if displaced by three to six sites", same, moved)
    quoted("Averaged over the distances from two to six chains", (min(FAR), max(FAR)) == (2, 6))
    profile = [[at(DOPING, f"far {dx}", "exchange", b)[0] for dx in DISPLACED] for b in BETA.values()]
    words("their mean over the distances from two to six chains hardly depends on the displacement.", 0, max(np.ptp(p) for p in profile), 0.007)
    words("One such event in about 20 images would be enough to explain the whole excess over the exchange at this distance.", 19, checks.rare_pairs(), 22)
    quoted("It cannot explain the excess three chains apart.")
    number("One such event in {21} images at $T=0.40t_x$, or in {24} images at $T=0.33t_x$", checks.rare_pairs(), checks.rare_pairs(beta=3.0))
    words("In 21 images there are about 50 doubly occupied sites.", 47, 21 * CLOUD * DOUBLES, 54)
    number("A round cloud of {109} sites has {87} pairs of sites two chains apart.", CLOUD, checks.cloud_pairs())

    # Hopping over two chains
    strength = {(r["chains"], r["site in between"]): r["hopping_Hz"] for r in read("two_chain_hopping.csv")}
    direct = {(r["chains"], r["site in between"]): r["with direct hopping_Hz"] for r in read("two_chain_hopping.csv")}
    simple, strong, weak = strength["simple expression", "neglected"], strength["higher", "singlet"], strength["lower", "singlet"]
    tx, ty = (1e3 * v for v in couplings(RAMP))
    second, exact = (1e3 * v for v in checks.exchange(ty / 1e3))
    number("This gives {22} Hz, much less than the coupling of the spins between the chains, $J_y\\approx{100}$ Hz.", simple, second)
    number("the hopping reaches {93} Hz and is as strong as the coupling of the spins", strong)
    for text in ("and is as strong as the coupling of the spins", "and as strong as the coupling of the spins"):
        words(text, 0.9, strong / second, 1.1)
    for text in ("the state that the exchange favours, the hopping between two higher chains is about four times as strong as the estimate",
                 "If the atom in between forms a singlet with the moving one, this hopping is about four times as strong as the simple estimate between two higher chains"):
        words(text, 3.8, strong / simple, 4.4)
    for text in ("Between two lower chains it then almost vanishes.", "and almost vanishes between two lower ones"):
        words(text, 0, weak / simple, 0.3)
    for text in ("If the spins form a triplet, or if the site in between is empty, the estimate of the authors holds.", "For the others the estimate of the authors holds."):
        each(text, 0.95, [strength[c, s] / simple for c in ("higher", "lower") for s in ("empty", "triplet")], 1.05)
    number("{93} Hz between higher and {5} Hz between lower chains, estimate {22} Hz", strong, weak, simple)
    singlets = [r["singlets"] for r in read("evaluation.csv") if (r["model"], r["D"], r["chi"]) == ("hopping", 16, 32)]
    words("In the calculated states slightly more than half of these pairs of atoms form a singlet", 0.5, np.mean(singlets), 0.6)
    each("and the mean strength between two higher chains is about 60 Hz", 55, checks.mean_strength(), 66)
    number("{49}% to {61}% of the pairs of atoms that take part in this hopping between two higher chains form a singlet. The mean strength is then {57} to {65} Hz, "
           "{2.6} to {2.9} times the estimate.", *(100 * f(singlets) for f in (min, max)), *checks.mean_strength(), *(v / simple for v in checks.mean_strength()))
    for text in ("the difference to the experiment grows to more than six times its statistical error (Table 2)",
                 "the difference is more than six times the statistical error (Table 2)"):
        each(text, 6, over(TWO, "hopping"), 9)
    for text in ("this pushes the holes apart and makes the difference two chains apart larger.", "It makes the difference larger, as the next section shows.",
                 "and the hopping should lower it further", "The hopping over two chains makes the difference at this distance larger."):
        for p in (RANDOM, LIKE_HOLES, HALF):
            words(text, 1.5, min(np.subtract(over(TWO, "hopping", p), over(TWO, place=p))), 8)
    words("In thermal equilibrium the hopping makes the excess two chains apart larger in all these cases.", 1.5,
          min(b - a for p in (RANDOM, LIKE_HOLES, HALF) for a, b in zip(over(TWO, place=p), over(TWO, "hopping", p), strict=True)), 8)
    quoted("With the hopping over two chains and the additional empty sites at random places, the calculated correlation two chains apart is negative",
           max(predictions(six, "0,2", "hopping", b)[0].mean() for b in BETA.values()) < 0)
    each("In our calculations the exchange alone already gives less than the measured value", 1.7, over(TWO), 2.4)
    words("Three chains apart the hopping changes little.", 0, max(abs(mean[RANDOM, THREE, "hopping", b][0] - mean[RANDOM, THREE, "exchange", b][0]) for b in BETA.values()), 0.008)
    pairs = {(name, T): predictions(six, name, "hopping", beta)[0].mean() for name in ("0,2 over low", "0,2 over high") for T, beta in BETA.items()}
    each("In the calculation the holes of two higher chains therefore avoid each other", -0.07, [pairs["0,2 over low", T] for T in BETA], -0.04)
    each("while those of two lower chains do not (Fig. 4a)", -0.01, [pairs["0,2 over high", T] for T in BETA], 0.01)
    each("On average over all chains the correlation at this distance becomes negative", -0.06, [predictions(six, "0,2", "hopping", b)[0].mean() for b in BETA.values()], -0.01)
    quoted("Two chains apart the holes should avoid each other, which the experiment does not show.",
           max(predictions(six, "0,2", "hopping", b)[0].mean() for b in BETA.values()) < 0 < measured("2c", TWO)[1][dopings > COVERED].mean())
    for p in (LIKE_HOLES, HALF):
        each("The disagreement remains in the other two cases.", 4, over(TWO, "hopping", p), 9)
    for text in ("the difference two chains apart is smaller, because the middle step of the hopping then looks like two empty sites at this distance",
                 "the calculation comes closer to the data two chains apart, because the middle step of the hopping then looks like two empty sites at this distance"):
        each(text, 1.5, np.subtract(over(TWO, "hopping"), over(TWO, "hopping", HALF)), 3)
    each("the difference two chains apart would still be more than four times the error in equilibrium", 4, over(TWO, "hopping", HALF), 6.5)
    each("But it is still more than four times its error", 4, over(TWO, "hopping", HALF), 6.5)
    for text in ("But it is still more than four times its error, and the calculated attraction between neighbouring chains is only about a quarter of the measured one.",
                 "The calculated attraction between neighbouring chains would then be only about a quarter of the measured one."):
        words(text, 0.2, np.mean([predictions(six, "0,1", "hopping", b, visible=0.5)[0].mean() for b in BETA.values()]) / measured("2c", NEAR)[1][dopings > COVERED].mean(), 0.3)

    pairs_of = lambda b, name: [r[name] for r in read("virtual_pairs.csv") if (r["doping"], r["beta"], r["image"], r["model"]) == (DOPING, b, "virtual pairs", "hopping")]
    number("and the single lattices differ there by up to {0.015}", np.ptp(pairs_of(2.5, "0,1 change")))
    quoted("We add half of this change to the results of the tensor network and of the published simulation.", PLACES[HALF] == {"visible": 0.5})
    each("In the third case of Table 2 half of the virtual hops are visible, which puts two atoms on about 1% of the sites.", 0.85, [50 * v for v in shares], 1.05)

    # Preparation, Table S2
    runs = list(wide_runs().values())
    parts, ranges = {T: checks.parts(T) for T in BETA}, checks.ranges()["The same after the freezing"][1]
    end, frozen = (parts[0.4][name] for name in ("Part formed at the end of the ramp", "The same after the freezing"))
    words("which differ by at most about 5 percentage points", 4.5, 100 * max(abs(np.subtract(parts[0.4][name], parts[0.33][name])).max() for name in parts[0.4]), 5.5)
    changed = {(name, T): checks.changed(TWO, "hopping", BETA[T], parts[T][name][1]) for name in parts[0.4] for T in BETA}
    errors = {key: -value / error for key, (value, error) in changed.items()}
    words("Over the whole ramp it has the effect of only 4 ms with the final coupling.", 3.5, checks.coupled_time(), 4.5)
    number("On average {78}% of the attraction and {38}% of the repulsion of the thermal state are left.", *(100 * v for v in frozen))
    for text in ("the attraction between neighbouring chains forms completely in this time", "At the end of the ramp the attraction between neighbouring chains is complete"):
        words(text, 0.95, end[0], 1.05)
    for text in ("but only about half of the repulsion between higher chains (Fig. 4b)", "but only about half of the repulsion two chains apart",
                 "only about half of this repulsion has formed at the end of the ramp"):
        words(text, 0.45, end[1], 0.55)
    number("We find between {23}% and {59}% of the repulsion, and {38}% on average.", *(100 * v for v in ranges), 100 * frozen[1])
    each("The difference to the experiment two chains apart then becomes a third smaller.", 0.3,
         [1 - changed["The same after the freezing", T][0] / changed["Thermal state", T][0] for T in BETA], 0.38)
    whole = [-np.divide(*checks.changed(TWO, "hopping", BETA[T], part)) for T in BETA for part in (*ranges, frozen[1])]
    each("Over the whole range the difference to the experiment two chains apart is still four to six times its error (Table S2).", 3.6, whole, 6.4)
    for text in ("It is still four to five times its statistical error.",
                 "It remains four to five times the error with the average repulsion that is left after the simulated ramp and the freezing"):
        each(text, 4, [errors["The same after the freezing", T] for T in BETA], 5.4)
    quoted("In the simulation this freezing also ends most of the virtual hops.", max(left_pairs) / end_pairs < 0.25 and max(frozen[k] / end[k] for k in (0, 1)) < 0.8)
    quoted("In the simulation the freezing reduces the correlations and also ends most of the virtual hops.", max(left_pairs) / end_pairs < 0.25)
    fast = [-np.divide(*checks.changed(TWO, "hopping", b, end[1], visible=0.5)) for b in BETA.values()]
    number("Two chains apart {2.8} times the error is then left at $T=0.40t_x$ and {3.5} times at $0.33t_x$", *fast)
    left = np.mean([predictions(six, "0,1", "hopping", b, change=[checks.partly(NEAR, end[0])], visible=0.5)[0].mean() for b in BETA.values()])
    text = "About three to four times the error is then left, and the calculated attraction between neighbouring chains is only about a quarter of the measured one"
    each(text, 2.7, fast, 4.3)
    words(text, 0.2, left / measured("2c", NEAR)[1][dopings > COVERED].mean(), 0.3)
    each("and about three to four times with the correlations at the end of the ramp", 2.7, fast, 4.3)
    weaker = [errors["$J_y=0.40t_x$", T] for T in BETA]
    for text in ("Neither the preparation nor a weaker coupling removes the difference",
                 "but this does not remove the difference, and neither does a weaker coupling between the spins", "This does not remove the difference to the experiment."):
        each(text, 3.6, whole + weaker, 6.4)
    for text in ("exceeds the calculated one by 0.02, about three times its error", "exceeds the calculated one, by about three times its error",
                 "and about three times without any repulsion (Table S2)"):
        each(text, 2.7, [errors["No repulsion", T] for T in BETA], 3.6)
    number("exceeds the calculated one by {0.02}", -changed["No repulsion", 0.4][0])
    average = lambda f: np.mean([f(r) for r in runs])
    along_spins, across_spins = mean_spins()
    ratios = average(lambda r: spin_ratio(r[0])), average(lambda r: spin_ratio(r["thermal"])), along_spins / across_spins
    number("is about {0.5} at the end of the ramp and {0.23} in equilibrium. The measured ratio is {0.38}.", *ratios)
    quoted("The spins indicate that the atoms were closer to equilibrium than in the simulation.", ratios[1] < ratios[2] < ratios[0])
    thermal = [spin_ratio(r) for r in read("small_lattices.csv") if r["lattice"] == "4 x 3" and r["T/tx"] in BETA and f"{r['Jy/tx']:.2f}" == "0.40"]
    number("it would be {0.37} in equilibrium", thermal[0])
    each("it would be 0.37 in equilibrium", 0.365, thermal, 0.375)
    each("However, the attraction between neighbouring chains would then be too weak.", 4,
         [-np.divide(*checks.changed(NEAR, "hopping", BETA[T], parts[T]["$J_y=0.40t_x$"][0])) for T in BETA], 7)
    row, = ([cell.strip() for cell in line.split("|")[2:4]] for line in checks.adjusted() if "J_y=0.79t_x" in line)
    quoted("The percentages for other values of $J_y$ belong to $0.40t_x$.", [T for T in BETA if [f"{100 * v:.0f}%" for v in parts[T]["$J_y=0.79t_x$"]] == row] == [0.4])
    number("two chains apart −{0.027}(6) after ramp and freezing, −{0.018}(6) without any repulsion",
           -changed["The same after the freezing", 0.4][0], -changed["No repulsion", 0.4][0])

    # Three tests
    lower = {T: pairs["0,2 over high", T] - pairs["0,2 over low", T] for T in BETA}
    left = [pairs["0,2 over high", T] - parts[T]["The same after the freezing"][1] * pairs["0,2 over low", T] for T in BETA]
    number("should be lower than that of two lower chains by {0.05} to {0.06}, and by about {0.02} if only the part exists", lower[0.4], lower[0.33], left[0])
    each("and by about 0.02 if only the part exists that is left after the ramp and the freezing", 0.015, left, 0.025)
    number("With the published number of images we expect an error of {0.013}", checks.error_of_kinds())
    number("For the published images we expect an error of {0.013} of this difference", checks.error_of_kinds())
    quoted("so the first test should come before this one")
    quoted("With the published number of images this difference could be recognized in equilibrium.", min(lower.values()) > 3 * checks.error_of_kinds())
    quoted("If only the part exists that is left after the ramp and the freezing, it could hardly be recognized.", max(left) < 2 * checks.error_of_kinds())
    held = lambda f: [average(lambda r: f(r, 5)), average(lambda r: checks.later(r, lambda t: f(r, t)))]          # after 5 ms, and the mean from then on
    each("the repulsion between higher chains should grow to about 80% of its thermal value or more", 0.78, held(lambda r, t: np.mean([formed(r, n, t) for n in REPULSION])), 0.95)
    each("The ratio of the spin correlations should fall from 0.5 to about 0.3", 0.25, held(lambda r, t: spin_ratio(r[t])), 0.35)
    each("and the attraction between neighbouring chains should stay the same", 0.95, held(lambda r, t: formed(r, "0,1", t)), 1.05)

    # Methods
    for text in ("o=\\frac{\\mathrm{Var}(N)-\\langle N\\rangle(1-n)}{\\langle N\\rangle^2}", "the formula for $o$ gives all eight published offsets to 0.0001",
                 "gives the eight published offsets to 0.00005"):
        words(text, 0, abs(checks.published_offset()), 0.00006)
    ty_network = (0.6 * (27**2 - (0.65 * 27) ** 2) / (4 * 27)) ** 0.5
    two_sites = checks.exchange(ty_network, 27.0, 0.65 * 27)
    number("The exchange of two sites is ${0.57}t_x$ in this solution. The model with the exchange only has $J_y={0.6}t_x$, "
           "so the two models differ by {5}% in the exchange as well.",
           two_sites[1], two_sites[0], 100 * (two_sites[0] / two_sites[1] - 1))
    number("These are the exchange $4t_x^2/U={0.15}t_x$ and the hopping over an occupied site.", 4 / 27)
    number("A direct hopping over two chains, −{7} Hz from the bands of the lattice, is left out.", direct["higher", "empty"] - strength["higher", "empty"])
    number("The last column includes the direct hopping of −{7} Hz over two chains", direct["higher", "empty"] - strength["higher", "empty"])
    small = {option: preparation(*option)["3 x 3", 0.15]["thermal"] for option in ((), ("direct", 1.0))}
    each("On 3 × 3 sites it weakens the repulsion of two higher chains by about a tenth.", 0.06, [1 - small["direct", 1.0][n] / small[()][n] for n in REPULSION], 0.14)
    number("At the mean number of holes this factor falls from {0.44} to {0.37} between the lowest and the highest doping.", max(factors), min(factors))
    words("a correlation of the holes appears in the image with the factor $[(1-a)h/n]^2$", 0, max(checks.scaling()), 0.01)
    spin_loss = [sum(c * a * (1 + DOUBLES / (LOSS * (1 - H / CLOUD) + DOUBLES)) for _, H, a, c in zip(*kinds(x), strict=True)) for x in measured("S2", NEAR, "spins")[0]]
    number("Spin correlations are reduced by {6}% to {14}%.", 100 * min(spin_loss), 100 * max(spin_loss))
    visible = [r for r in read("virtual_pairs.csv") if (r["doping"], r["image"]) == (DOPING, "virtual pairs")]
    number("Between {1.2}% and {1.5}% of the sites then hold two atoms.", *(100 * f(r["doubles"] for r in visible) for f in (min, max)))
    quoted("These open lattices have only two thirds or three quarters of a bond across the chains per site.", {checks.BONDS[r["lattice"]] for r in visible} == {2 / 3, 3 / 4})
    number("Between neighbouring chains it is −{0.06} to −{0.08} at a doping of 18%, and", *(-f(r["0,1 change"] for r in visible) for f in (max, min)))
    quoted("$J_y=0.5t_x$ and an exchange of $0.15t_x$ along the chains")
    density, chart, curves, cold = checks.free_hole_test()
    for text in ("Free holes on separate chains reproduce the published density for two holes per chain to 0.003", "they agree with it to 0.003",
                 "The densities agree with the published ones for two holes per chain to 0.003."):
        words(text, 0.002, density, 0.003)
    text = "agree with free holes to 0.003 at all distances along the chains for $T=0.41t_x$, and to 0.005 for all temperatures above $0.4t_x$"
    words(text, 0.002, chart, 0.003)
    words(text, 0.003, curves, 0.005)
    words("and the correlations two chains apart to 0.005", 0.003, max(chart, curves), 0.005)
    share = images_taken() / images_taken().sum()
    words("Two holes per chain are more than in practically all images.", 0, (share * hole_numbers()[round(0.25 * CLOUD):].sum(0)).sum(), 0.001)
    lowered = [simulation(d)[3] - simulation(d, density=checks.one_hole_density())[3] for d in SIMULATED]
    number("the density appears only in Fig. S10, for a lattice with 8 × 4 sites. It would lower the values in the image by at most {0.008}.", max(lowered))
    each("It would lower the values in the image by at most 0.008.", 0, lowered, 0.0085)
    states = [np.load(p) for p in sorted((ROOT / "data/samples").glob("*_12x12_D16_beta*.npz"))]
    about, (rounds, walkers, _) = [json.loads(str(s["about"])) for s in states], states[0]["occupation"].shape
    for key in ("D", "L", "chi"):
        assert len({a[key] for a in about}) == 1
    for text in ("with bond dimension $D={16}$, on {12} × {12} sites with an edge", "with bond dimension $D={16}$ on {12} × {12} sites with an edge"):
        number(text, about[0]["D"], about[0]["L"], about[0]["L"])
    number("gives {4096} images from {256} independent chains for every state, with {32} states per bond in the contraction", rounds * walkers, walkers, about[0]["chi"])
    grid = [[r["doping"] for r in network(m, b)] for m, b in THEORIES]
    quoted("For each model and temperature we calculated six densities", {len(g) for g in grid} == {6})
    words("which cover hole densities from at most 10% to at least 25%", 0.05, max(min(g) for g in grid), 0.10)
    words("which cover hole densities from at most 10% to at least 25%", 0.25, min(max(g) for g in grid), 0.30)
    atoms = read("evaluation.csv")
    for text in ("In these states they have equal means between {54} and {67} on the 144 sites", "within 0.4, between {54} and {67} in the different states"):
        number(text, *(f(r[c] for r in atoms if r["beta"] < 3.4 for c in ("atoms down", "atoms up")) for f in (min, max)))
    used_states = [r for r in atoms if (r["D"], r["chi"]) == (16, 32) and r["beta"] < 3.4]
    apart = {(r["model"], r["beta"], r["mu"]): abs(r["holes higher"] - r["holes lower"]) for r in used_states}
    for text in ("The densities of the holes in the two kinds of chains differ by at most {0.010}.", "The densities of their holes differ by at most {0.010}"):
        number(text, max(apart.values()))
    first = min((r for r in used_states if (r["model"], r["beta"]) == ("hopping", 3.0)), key=lambda r: r["holes higher"])
    number("which is {12}% at the lowest density at $T=0.33t_x$", 200 * (first["holes higher"] - first["holes lower"]) / (first["holes higher"] + first["holes lower"]))
    quoted("a small potential of $\\mp0.045t_x$ gives the higher and the lower chains nearly the same density",
           {a["potential"] for a in about if a["model"] == "hopping"} == {-0.045})
    words("both have the same mean within 0.4", 0.2, max(abs(r["atoms down"] - r["atoms up"]) for r in atoms), 0.4)
    number("and a standard deviation of {3.5} to {4.3}", *(f(r["atoms spread"] for r in atoms) for f in (min, max)))
    each("and vary by about 4", 3.5, [r["atoms spread"] for r in atoms], 4.5)
    for text in ("For the tensor network both give the same to 0.001 on average.", "both agree to 0.001 on average over the states"):
        each(text, -0.0005, [m for m, _ in checks.evaluation("ratios").values()], 0.0005)
    final = [run["thermal"]["T/tx"] for run in preparation().values()]
    number("the atoms end at ${0.3}t_x$ to ${0.5}t_x$ of the final value", min(final), max(final))
    quoted("With temperatures of $0.15t_x$ and $0.20t_x$, for the $t_x$ of that time", {start for _, start in preparation()} == {0.15, 0.2})
    quoted("on open lattices of 3 × 3, 4 × 3, 5 × 3 and 4 × 4 sites", {lattice for lattice, _ in preparation()} == {"3 x 3", "4 x 3", "5 x 3", "4 x 4"})
    for text in ("The evolution in time while the atoms are prepared, on lattices of up to {16} sites.", "The lattices in the simulation have at most {16} sites.",
                 "Exact evolution of up to {16} sites", "at most {16} sites in real time"):
        number(text, max(int(lattice[0]) * int(lattice[-1]) for lattice, _ in preparation()))
    words("The single results differ by more than a factor of two.", 2, ranges[1] / ranges[0], 3)
    quoted("which change linearly during the ramp of 56 ms. The evolution starts 30 ms before its end", RAMP == 56)
    number("The mean density of the holes is {14}%, as in the images on average.", 100 * np.mean([checks.mixture(round(x * CLOUD))[0] / CLOUD for x in six]))
    attraction, corrected, uncorrected = (checks.frozen_parts(name) for name in ("0,1", *REPULSION))
    number("{74}% or {81}% of the attraction is left, and between {63}% and {96}% of the repulsion",
           *(100 * v for v in (*attraction, min(corrected + uncorrected), max(corrected + uncorrected))))
    number("the frozen state of the complete model has {74}% (linear) or {81}% (exponential) of the attraction", *(100 * v for v in attraction))
    number("Of the repulsion it has {63}% or {96}% with the correction for the numbers of holes, and {65}% or {89}% without it.", *(100 * v for v in (*corrected, *uncorrected)))

    # Checks
    across = [(0, 1), (1, 1), (0, 2), (0, 3)]
    error4 = {(m, D): checks.network_error(m, D) for m in ("exchange", "hopping") for D in (16, 24)}
    largest = {D: max(((abs(error4[m, D][d][0]), m, d) for m in ("exchange", "hopping") for d in across)) for D in (16, 24)}
    number("As means over four states, the correlations across the chains with $D=16$ differ from it by at most {0.015} in both models.", largest[16][0])
    number("On 4 × 4 sites its correlations across the chains, as means over four states, differ from an exact solution by at most {0.015}.", largest[16][0])
    single, single_error = checks.single_states()
    for text in ("Single states differ by up to {0.030}, with errors of up to {0.025}.",
                 "single states differ from the exact solution by up to {0.030}, with errors of up to {0.025}."):
        number(text, single, single_error)
    few, found, noise4 = checks.small_test()
    for text in ("The states with the higher chemical potential have {11}% to {14}% holes.", "On 4 × 4 sites, states with {11}% to {14}% holes show no change",
                 "At {11}% to {14}% holes $D=24$ was tested on 4 × 4 sites alone."):
        number(text, 100 * min(few), 100 * max(few))
    number("With $D=24$ their correlations across the chains change by {0.018} (root mean square), less than the errors of {0.024}.", found, noise4)
    number("beyond the sampling errors of {0.024}", noise4)
    words("show no change from $D=16$ to $D=24$ beyond the sampling errors", 0, found / noise4, 1.1)
    quoted("The largest deviation makes the repulsion two chains apart too weak.", largest[16][1:] == ("hopping", (0, 2)) and error4["hopping", 16][0, 2][0] > 0)
    number("With $D=24$ the deviations of the means are at most {0.010} and agree with the sampling errors.", largest[24][0])
    words("With $D=24$ the deviations of the means are at most 0.010 and agree with the sampling errors.", 0,
          max(abs(np.divide(*error4[m, 24][d])) for m in ("exchange", "hopping") for d in across), 1.6)
    parts4 = [row for m in ("exchange", "hopping") for D in (16, 24) for row in checks.energies(m, D)]
    energies = [(energy[1] / energy[0] - 1, abs(energy[2] / energy[0])) for row in parts4 for energy in row[2:] if not np.isnan(energy[1])]
    words("The energies along and across the chains differ from the exact ones by at most about 2%", 0, max(abs(v) for v, _ in energies), 0.022)
    number("with sampling errors of {0.4}% to {1.5}%", *(100 * f(e for _, e in energies) for f in (min, max)))
    size, noise, left_over = checks.typical_change(24, 48)
    quoted("On 12 × 12 sites, two states of the model with the hopping were calculated with $D=24$.", checks.tested_states(24, 48) == [("hopping", 2.5), ("hopping", 3.0)])
    number("Their correlations differ from those with $D=16$ by {0.016} (root mean square), about twice the sampling error.", size)
    words("about twice the sampling error", 1.7, size / noise, 2.3)
    number("Single correlations change by {0.016} (root mean square), about twice the sampling error, in both directions. In the images this shrinks to about {0.005}.",
           size, checks.bond_error())
    quoted("two states of the model with the hopping were also calculated with $D=24$", len(checks.tested_states(24, 48)) == 2)
    two = [checks.more_states("hopping", b, 24, 48, TWO)[0] for b in BETA.values()]
    quoted("The changes have both signs, also two chains apart.", min(two) < -0.005 and max(two) > 0.005)
    number("Without the sampling errors {0.013} is left. In the images it shrinks like every correlation, to about {0.005}.", left_over, checks.bond_error())
    number("They do not contain the effect of the bond dimension, about {0.005}.", checks.bond_error())
    for text in ("The model with the exchange only, on which the excess two and three chains apart rests, was also tested with $D=24$ on 4 × 4 sites alone.",
                 "The model with the exchange only, on which the excess two and three chains apart rests, was tested with $D=24$ on 4 × 4 sites alone."):
        quoted(text, not any(network("exchange", b, D=24, chi=48) for b in BETA.values()))
    holes = {key: [r["doping"] for b in BETA.values() for r in network(key[0], b, D=key[1], chi=key[2])] for key in checks.TESTS}
    wanted = [checks.mixture(round(x * CLOUD))[0] / CLOUD for x in six]
    text = "These states have about 23% holes, more than the {11}% to {17}% that belong to the dopings of Table 2."
    number(text, 100 * min(wanted), 100 * max(wanted))
    each(text.replace("{", "").replace("}", ""), 0.225, holes["hopping", 24, 48], 0.235)
    number("The states in this table have {22}% to {23}% holes, and the six dopings correspond to {11}% to {17}%.",
           *(100 * f(v for key in holes for v in holes[key]) for f in (min, max)), 100 * min(wanted), 100 * max(wanted))
    quoted("For $D=24$ the contraction keeps 48 states.", {(r["D"], r["chi"]) for r in read("other_states.csv") if r["D"] == 24} == {(24, 48)})
    quoted("The effect of the bond dimension is not included.")
    text = "the correlations in one state of each model change by {0.008} (root mean square), half as much as with $D=24$"
    number(text, checks.typical_change(16, 64)[0])
    words(text.replace("{", "").replace("}", ""), 0.4, checks.typical_change(16, 64)[0] / size, 0.6)
    quoted("in one state of each model", checks.tested_states(16, 64) == [("exchange", 2.5), ("hopping", 2.5)])
    number("The changes with $D=24$ have a root mean square of {0.016}, and their sampling errors {0.008}. Without the sampling errors {0.013} is left. "
           "In the images this shrinks to {0.005}", size, noise, left_over, checks.bond_error())
    number("The changes with 64 states in the contraction have a root mean square of {0.008}.", checks.typical_change(16, 64)[0])
    contraction = {m: [checks.more_states(m, 2.5, 16, 64, d) for d in (*checks.NEAR, (0, 4))] for m in ("exchange", "hopping")}
    each("For the exchange only they agree with the sampling errors.", -1.7, [v / e for v, e in contraction["exchange"]], 1.7)
    same = {r["model"]: r["same images"] for r in read("other_states.csv") if r["chi"] == 64}
    number("In the model with the hopping {62}% of the images are the same in both runs", 100 * same["hopping"])
    quoted("which used the same random numbers, and the errors are smaller.", max(e for _, e in contraction["hopping"]) < min(e for _, e in contraction["exchange"]))
    largest_change = max(contraction["hopping"], key=lambda v: abs(v[0]))
    number("The largest change there is −{0.016}(6).", -largest_change[0])
    words("The largest change there is −0.016(6).", 0.0055, largest_change[1], 0.0065)
    models = {}
    for r in read("complete_model.csv"):
        if (r["lattice"], r["beta"]) == ("3 x 3", 2.5):
            models.setdefault(r["model"], []).append([r[c] for c in ("0,1", "0,2", "1,1")])
    models = {name: np.mean(rows, 0) for name, rows in models.items()}
    tested = [r for r in read("virtual_pairs.csv") if (r["image"], r["model"], r["beta"]) == ("virtual pairs, no atom lost", "hopping", 2.5)]
    seen = np.mean([[r[c] for c in ("0,1", "0,2", "1,1")] for r in tested], 0)
    words("On 3 × 3 sites it agrees with the complete Hubbard model to about 0.01 across the chains", 0.005, max(abs(models["exact terms"] - models["complete"])), 0.013)
    number("and to {0.014} if the virtual hops are visible", max(abs(seen - models["complete, virtual pairs visible"])))
    number("The terms used here give the repulsion two chains apart to {0.006}, while those of the second order make it too strong by {28}%.",
           abs(models["exact terms"] - models["complete"])[1], 100 * (models["second order"] / models["complete"] - 1)[1])
    words("With perturbation theory of second order the repulsion two chains apart would be too strong by about 30%.", 0.25,
          (models["second order"] / models["complete"] - 1)[1], 0.35)
    number("Averages over 100, 64 and 36 sites in the middle of the lattice differ by at most {0.018} across the chains.",
           max(np.ptp([at(DOPING, column(d), m, b, margin=k)[0] for k in (1, 2, 3)]) for d in AGAINST_DOPING for m, b in THEORIES))
    limits = {d: max(abs(at(DOPING, column(d), m, b, doubles=s)[0] - at(DOPING, column(d), m, b)[0]) for s in (0.019, 0.027) for m, b in THEORIES)
              for d in ((1, 0), *AGAINST_DOPING)}
    number("change the correlation of neighbours in a chain by {0.02} and those across the chains by at most {0.006}", limits[1, 0], max(limits[d] for d in AGAINST_DOPING))
    lower_too = [sorted(-np.divide(*mean_of(*differences(d, "exchange", b, covered=0)[1:])) for b in BETA.values()) for d in (TWO, THREE)]
    number("the excess over the exchange is {1.5} to {2.1} times its error two chains apart and {2.6} to {2.7} times its error three chains apart", *lower_too[0], *lower_too[1])
    quoted("Lower dopings, a smaller region of the average, another share of doubly occupied sites and a slower ramp do not change the conclusions.",
           min(sum(lower_too, [])) > 1.4 and max(limits[d] for d in (TWO, THREE)) < 0.007)
    third = [at(DOPING, "3,0", m, b) for m, b in THEORIES]
    each("At a distance of three sites the measured repulsion is stronger than the calculated one, by two to three times the error.", 1.7,
         [(v - measured("2b", (3, 0))[1, 0]) / np.hypot(e, measured("2b", (3, 0))[2, 0]) for v, e in third], 3.1)

    # AGENTS.md
    quoted("Do not say that the experiment proves stripes or that it rules out the hopping over two chains.")
    quoted("Do not present the disagreement two chains apart as new.")
    quoted("Do not combine the significance of different distances or dopings.")

    # supplementary/checks.md
    number("by {0.011}, {0.022} and {0.045} at $T/t_x=0.35$, 0.30 and 0.25", *(cold[0.125, T] for T in (0.35, 0.3, 0.25)))
    words("they differ from the source data in Table 1 of the report by 0.001", 0.0005,
          max(abs(simulation(d, temperature=0.41)[3] - simulation(d)[3]) for d in (NEAR, TWO)), 0.0015)
    images = images_taken()
    n, variance, missing, missing_variance = checks.histogram()
    number("The bars of Fig. S5a add up to 10,{416} images", images.sum() - 10000)
    number("has the mean {20.7} and the variance {16.4}. In our description, {6.5} of them are not holes on average, with a variance of {6.3}.",
           n, variance, missing, missing_variance)
    number("agrees with the published one to {0.004}", checks.published_distribution())
    number("the offsets would differ by +{0.021}", checks.published_offset(DOUBLES))
    words("the correlations change on average by at most 0.002", 0.001, max(abs(m) for m, _ in checks.evaluation("sorted").values()), 0.0024)
    number("The correlations agree to {0.001} across the chains and to {0.009} along them.", *checks.scaling())
    below = {(m, b): sum(c for _, H, _, c in zip(*kinds(six[0]), strict=True) if H / CLOUD < network(m, b)[0]["doping"]) for m, b in THEORIES}
    number("At a doping of 15.6% this concerns {23}% of the images in the model with the hopping at $T=0.40t_x$, and at most {11}% in the others.",
           100 * below["hopping", 2.5], 100 * max(v for key, v in below.items() if key != ("hopping", 2.5)))
    number("give $t_x={163}$ Hz, $t_y={252}$ Hz and an exchange of {100} Hz at the end", tx, ty, second)
    number("The exchange has {61}% of its final strength 2 ms before the end of the ramp, {24}% at 6 ms and {10}% at 10 ms.",
           *(100 * checks.growing_exchange(t) for t in (2, 6, 10)))
    number("Its integral over the time corresponds to {4.2} ms at full strength", checks.coupled_time())
    number("The authors give the formula $t_y^2/\\Delta$, which means {22} Hz. They also write that $J_y$ is about three times this hopping, "
           "which would mean about {35} Hz.", simple, 104 / 3)
    without = {(r["lattice"], r["stage"]): r["0,1"] for r in read("freezing.csv") if r["model"].startswith("without")}
    number("weakens the attraction by {9}% to {18}% on 3 × 3 sites and by {7}% to {13}% on 4 × 3 sites",
           *(100 * (1 - without[lattice, f"frozen {s}"] / without[lattice, "end of the ramp"]) for lattice in ("3 x 3", "4 x 3") for s in ("linearly", "exponentially")))
    words("Only a tilt of 200 Hz, twice the exchange, changes the two numbers strongly", 1.9, 200 / exact, 2.2)
    # Statements that stand in two files, so that a change in one of them is noticed
    for text in ("In the other two cases of Table 2 the excess is one to three times its statistical error two chains apart, and two to three times three chains apart.",
                 "In the calculated states slightly more than half of these pairs of atoms form a singlet",
                 "These states have about 23% holes, more than the 11% to 17% that belong to the dopings of Table 2.",
                 "On 3 × 3 sites it agrees with the complete Hubbard model to about 0.01 across the chains", "For each model and temperature we calculated six densities",
                 "The effect of the bond dimension is not included."):
        quoted(text, claims.text.count(text) == 2)
    return claims.finish()


if __name__ == "__main__":
    sys.exit(main())
