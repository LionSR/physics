"""Recompute the numbers of the report from the tables in data/ and compare them with the printed ones.

usage: check_claims.py

Every line below quotes the report, README.md, AGENTS.md, supplementary/checks.md or the README.md of this folder. The check fails if the text has
changed, if a calculated value does not round to the number in braces, or if a statement in words leaves the limits that are printed with it.
"""
import sys

import numpy as np

import checks
from common import ROOT, Claims, read
from compare import (DISTANCES, LARGE, SMALL, STARTS, WHOLE, average, excess, expansion, half_filled, inside, measured, network, network_points, published,
                     simulation, warm)
from table01_excess import excesses, lines, printed, scores, stripes, supplement


def main():
    claims = Claims()
    for name in ("supplementary/checks.md", "code/figure-reproduction/README.md"):
        claims.text += " " + " ".join((ROOT / name).read_text(encoding="utf-8").split())
    number, words = claims.number, claims.words
    for line in lines():
        claims.row(line, "Table 1 or 2")
    for line in supplement():
        claims.row(line, "supplementary/checks.md")
    far = DISTANCES[1:]
    cold = {(r, t, d2): excess(measured(r, d2), t, d2) for r in (3, 4, 5) for t in (0, 0.1, 0.15) for d2 in DISTANCES}
    mean = {key: average(*points) for key, points in cold.items()}
    dopings = 100 * measured(3, 1)[0]

    # The experiment, Fig. 1 and Tables 1 and 2
    number("prepared six clouds with a doping between {3}% and {20}%", min(dopings), max(dopings))
    words("Between nearest neighbours, experiment and simulation agree at every doping (Fig. 1a).", 0, max(np.abs(cold[3, 0, 1][0]) / cold[3, 0, 1][1]), 1.1)
    words("At the other three distances all measured values lie above the simulation of the ground state", 0, min(min(cold[3, 0, d2][0]) for d2 in far), 1)
    number("For a single cloud the difference is at most {2.7} times its error.", max(max(cold[3, 0, d2][0] / cold[3, 0, d2][1]) for d2 in far))
    significance = {}   # mean excess divided by its error without and with the uncertainty of the camera, for the three rows of supplementary/checks.md
    for label, results, camera in (("3", [mean[3, 0, d2] for d2 in DISTANCES], checks.camera_error(3)), ("5", [mean[5, 0, d2] for d2 in DISTANCES], checks.camera_error(5)),
                                   ("warm", [average(*excess(warm(0.264, d2), 0.264, d2)) for d2 in DISTANCES], checks.warm_camera_error())):
        significance[label] = [(value / error, value / np.hypot(error, c)) for (value, error), c in zip(results, camera, strict=True)]
    for text, label in (("| Disk with radius 3 | {1.0}, {0.8} | {3.9}, {3.2} | {3.4}, {2.8} | {2.0}, {1.6} |", "3"),
                        ("| Disk with radius 5 | {0.9}, {0.6} | {6.2}, {4.1} | {5.3}, {3.6} | {3.8}, {2.7} |", "5"),
                        ("| {1.4}, {0.9} | {4.8}, {3.3} | {4.2}, {3.2} | {5.5}, {4.1} |", "warm")):
        number(text, *np.ravel(significance[label]))
    for k in (1, 2):
        words("At the distances √2 and 2 it is about three times its error, even if the uncertainty of the camera is included (Table 1).", 2.7, significance["3"][k][1], 4)
        words("is about three times its error at the distances √2 and 2", 2.7, significance["3"][k][1], 4)
    words("one to two times its error at √5, and at most one error bar between nearest neighbours", 1, significance["3"][3][1], 2)
    words("one to two times its error at √5, and at most one error bar between nearest neighbours", 0, significance["3"][0][1], 1)
    number("which is common to all clouds and can change their mean by up to {0.007}", max(np.abs(np.subtract([values[k] for values in checks.camera(r).values()], mean[r, 0, d2][0])).max()
                                                                                             for r in (3, 5) for k, d2 in enumerate(DISTANCES)))
    k = np.argmin(np.abs(dopings - 15))
    value = measured(3, 2)[1, k]
    words("at a doping of 15%, the measured value at the distance √2 is about three quarters larger than the simulated one", 0.65, value / (value - cold[3, 0, 2][0][k]) - 1, 0.85)

    # Temperature and doping
    words("The correlations of the approximate simulation change little up to $T=0.1t$, and the excess stays the same (Table 2).", 0,
          max(abs(mean[3, 0.1, d2][0] - mean[3, 0, d2][0]) for d2 in DISTANCES), 0.006)
    for d2 in DISTANCES:
        words("Above this temperature they become weaker and the excess grows.", 0.003, mean[3, 0.15, d2][0] - mean[3, 0, d2][0], 0.03)
    left = {}   # what the shift that removes the excess at √2 or 2 leaves between nearest neighbours, in units of the error
    for region, text, low, high in ((3, "their correlation would then be too weak in the experiment by about three error bars", 2.7, 3.3),
                                    (5, "and by five to six in the larger disk", 4.8, 6.1)):
        doping, value, *_ = measured(region, 1)
        for d2 in (2, 4):
            shift = checks.shift(region, d2)[0]
            words("all dopings would have to be lower by about three percentage points", 2.5, -100 * shift, 3.5)
            left[region, d2] = -np.mean(value - simulation("CP-AFQMC", 0, 1, np.maximum(doping + shift, 0))) / mean[region, 0, 1][1]
            words(text, low, left[region, d2], high)
    number("too weak by {3.2} and {2.9} times the error in the smallest disk, and by {5.8} and {4.9} times in the largest one", *left.values())
    change = [100 * abs(measured(3, 1, f)[0] - measured(3, 1)[0]).max() for f in (0.988, 1.0)]
    words("this uncertainty changes the doping by less than one percentage point", 0, max(change), 1)

    open_edge = [value for value, _ in checks.ground_state()]   # half filling, no edge minus edge
    words("At half filling an edge changes the correlation at the distance √2 by less than 0.01 and weakens it at the distance 2.", 0, abs(open_edge[1]), 0.01)
    words("At half filling an edge changes the correlation at the distance √2 by less than 0.01 and weakens it at the distance 2.", 0.005, open_edge[2], 0.05)

    # Higher temperatures, Fig. 2b
    exact = {(t, d2): average(*excess(inside(published("DQMC", t, d2)), t, d2)) for t in (0.25, 0.33) for d2 in DISTANCES}
    words("Between nearest neighbours the two simulations agree.", 0, abs(exact[0.25, 1][0]) / exact[0.25, 1][1], 1.5)
    words("At the distance √2 the exact one is stronger, by four times the error.", 3.5, exact[0.25, 2][0] / exact[0.25, 2][1], 4.5)
    for d2 in (4, 5):
        difference, error = excess(checks.exact_points(d2), 0.25, d2)
        for value in difference[:2] / error[:2]:
            words("At the distances 2 and √5 it is stronger at dopings of 6% and 9%", 1.5, value, 5)
        for value in difference[2:] / error[2:]:
            words("while above 13% its errors are too large to tell", -1.5, value, 1.5)
            words("and above a doping of 13% its errors are too large to test the distances 2 and √5", -1.5, value, 1.5)
        value = average(difference, error)[0]
        words("its mean excess at the distances 2 and √5 would be smaller, 0.005", 0.0045, value, 0.0055)
    for k, d2 in enumerate(far, 1):
        words("lies above the approximate simulation at all three distances, by more than three times its error", 3, min(significance["warm"][k]), 10)
        words("The measurement with warmer atoms exceeds the approximate simulation at all three distances by more than three times its error", 3, min(significance["warm"][k]), 10)
    for d2 in (2, 4):
        words("shows no excess at the distances √2 and 2.", -1, np.divide(*average(*excess(warm(0.332, d2), 0.332, d2))), 0.5)
        words("The excess of the cold atoms at these distances is therefore not an error of the apparatus that is the same at every temperature.", 3, checks.colder(lambda x: measured(3, x), d2), 5)
    words("At the distance √5 the measurement cannot tell.", 0, checks.colder(lambda x: measured(3, x), 5), 2)
    number("by {3.5} times the error of the difference at the distance √2, {3.1} times at the distance 2 and {1.5} times at √5", *(checks.colder(lambda x: measured(3, x), d2) for d2 in far))
    words("At the distance √2 this is still four times the error", 3.5, np.divide(*exact[0.33, 2]), 4.5)
    words("The error of the approximate simulation thus seems to grow when the temperature falls", 2.5, (exact[0.25, 2][0] - exact[0.33, 2][0]) / np.hypot(exact[0.25, 2][1], exact[0.33, 2][1]), 5)
    hot = {(t, d2): average(*excess(warm(t, d2), t, d2, "DQMC")) for t in (0.264, 0.332) for d2 in DISTANCES}
    for d2 in DISTANCES:
        words("the two simulations differ on average by at most 0.005 at every distance", 0, abs(exact[0.33, d2][0]), 0.005)
        words("It agrees with the exact simulation within two error bars at all four distances.", 0, np.divide(*hot[0.264, d2]), 2)
        words("The measured correlations lie slightly above it at all four distances.", 0.003, hot[0.264, d2][0], 0.009)
    number("+{0.008}({4}), +{0.005}({5}), +{0.005}({5}) and +{0.008}({4}) at the lower temperature", *np.ravel([(v, 1e3 * e) for v, e in (hot[0.264, d2] for d2 in DISTANCES)]))
    number("−{0.005}({4}), −{0.005}({4}), −{0.005}({6}) and, without a published error, +{0.004}", *np.abs(np.ravel([(v, 1e3 * e) for v, e in (hot[0.332, d2] for d2 in DISTANCES)])[:7]))
    number("The mean of all five rows is −{0.003}({2}), +{0.016}({4}), +{0.005}({5}) and +{0.005}({4}).",
           *np.abs(np.ravel([(v, 1e3 * e) for v, e in (average(*excess(checks.exact_points(d2), 0.25, d2)) for d2 in DISTANCES)])))

    # Series expansion, Figs. 1 and 2a
    series = {d2: average(*excess(expansion(0.1, d2), 0.1, d2)) for d2 in DISTANCES[:2]}
    words("Between nearest neighbours the series agrees with the approximate simulation.", 0, abs(series[1][0]) / series[1][1], 1)
    words("At the distance √2 it lies above it by as much as the experiment does", 0, abs(series[2][0] - mean[3, 0, 2][0]) / np.hypot(series[2][1], mean[3, 0, 2][1]), 0.5)
    words("At the distance √2 it lies above it by as much as the experiment does", 3, series[2][0] / series[2][1], 6)
    for d2 in DISTANCES[:2]:
        value, error = checks.against_series(measured(3, d2), d2)
        words("and at both distances it agrees with the measured values", 0, max(np.abs(value) / error), 1.1)
        value, error = excess(expansion(0.25, d2), 0.25, d2, "DQMC")
        words("At $T=0.25t$ it agrees with the exact simulation at both distances and all three dopings within the errors.", 0, max(np.abs(value) / error), 1)
    number("Green: series expansion at $T=0.1t$ for dopings from {10}% to {21}%.", *(100 * expansion(0.1, 1)[0][[0, -1]]))
    warmer, colder = (expansion(t, 2)[:, 0] for t in (0.15, 0.1))
    words("At a doping of 10% the correlation at the distance √2 is the same at $T=0.15t$ as at $T=0.1t$ within the errors", 0, abs(warmer[1] - colder[1]) / np.hypot(warmer[2], colder[2]), 1)
    growth = [excess(expansion(t, 2), t, 2)[0][0] for t in (0.25, 0.15, 0.1)]   # at a doping of about 10%
    for value in growth[1:]:
        words("The excess over the approximate simulation at this doping is several times larger than at $T=0.25t$.", 3, value / growth[0], 5)
    number("the excess at $T=0.15t$ is larger than that at $T=0.25t$ by {3.6} times the error of the difference", checks.growth_of_the_series())
    dense = [average(*excess(measured(3, d2)[:, 2:], 0, d2)) for d2 in DISTANCES]
    number("+{0.007}({8}), +{0.035}({9}), +{0.031}({9}) and +{0.017}({8}) at the four distances", *np.ravel([(v, 1e3 * e) for v, e in dense]))
    words("Two of the six clouds have a lower doping than the series.", 0.09, measured(3, 1)[0][2], 0.1)
    for (value, _), d2 in zip(dense, DISTANCES, strict=True):
        words("Without them the mean excess of the experiment is the same.", 0, abs(value - mean[3, 0, d2][0]), 0.0015)

    # Sum over the distances
    (_, _, _, near, _, total), (_, _, _, _, simulated, _), *clouds = checks.sums()
    rest = total[0] - near[0], np.hypot(total[1], near[1])   # all distances beyond √2 in the series
    for text in ("the distances 0, 1 and √2 alone already give the whole sum within its error", "is already accounted for by the site itself and the distances 1 and √2",
                 "In an infinite lattice the contributions of all longer distances must therefore nearly cancel."):
        words(text, 0, abs(rest[0]) / rest[1], 0.5)
    for far_part in (simulated, *(cloud[4] for cloud in clouds)):
        words("The distances 2 and √5 contribute positively, both in the experiment and in the approximate simulation", 5, far_part[0] / far_part[1], 50)
        words("so there should be negative correlations farther away", 2, (far_part[0] - rest[0]) / np.hypot(far_part[1], rest[1]), 5)
    for text in ("but it does not support the excess at longer distances", "The published sum of the series over all distances does not support the excess at these distances.",
                 "For longer distances it gives only a sum, which does not support the excess of the experiment.", "and the published sum over all distances does not support it"):
        words(text, 2, (clouds[0][4][0] - rest[0]) / np.hypot(clouds[0][4][1], rest[1]), 5)
    number("all distances beyond √2 must therefore contribute −{0.1}({3}) together", -rest[0], 10 * rest[1])
    number("those beyond √5 must contribute −{0.7}({3}), and −{1.2}({3}) if the cloud with a doping of {9.7}% is right",
           *(x for part in (simulated, clouds[0][4]) for x in (part[0] - rest[0], 10 * np.hypot(part[1], rest[1]))), 100 * clouds[0][2])
    number("Their sum is {2.49}({18}) there.", *(k * r[c] for r in read("structure_factor.csv") if (r["T"], r["qx"]) == (0.25, "pi") for k, c in ((1, "value"), (100, "error"))))
    number("contribute {2.21} at a doping of 10%, but only {1.56} at 17.6%", *map(checks.sum_at_higher_temperature, (0.1, 0.176)))
    largest = 100 * measured(5, 1)[0]   # dopings of the largest disk
    similar = np.argmin(np.abs(largest - 10))   # the cloud with the doping closest to that of the sum
    for k, (doping, (closer, farther)) in enumerate(zip(largest, checks.long_distances(), strict=True)):
        if k == similar:
            for text in ("The cloud with the most similar doping does not show them. Its correlations remain positive on average up to about seven sites.",
                         "In the cloud with the most similar doping the correlations remain positive on average up to about seven sites.",
                         "Up to seven sites, the mean is clearly positive in the cloud with a doping of 11.8%, which is the most similar one to the series."):
                words(text, 2, closer[0] / closer[2], 20)
            words("Beyond this distance it is small and not clearly different from zero", 0, farther[0] / farther[2], 1)
            words("Beyond this distance it is small and not clearly different from zero", 0, farther[0] / farther[1], 2.5)
        if doping > 12:
            for text in ("In the clouds with more holes the correlations beyond this distance are weak and mostly negative.", "For dopings of 14% and more, most correlations beyond this distance are negative.",
                         "and for higher dopings most of the values are negative there"):
                words(text, 0.6, farther[3] / farther[4], 1)
            words("In the clouds with more holes the correlations beyond this distance are weak and mostly negative.", 0, abs(farther[0]) / farther[2], 1)
    warmer, (gap, noise) = expansion(0.25, 2)[0], excess(expansion(0.25, 2), 0.25, 2)
    for doping, value, error in zip(expansion(0.1, 2)[0], *excess(expansion(0.1, 2), 0.1, 2), strict=True):
        if doping > 0.12:
            words("At higher dopings the errors are too large to show this.", 0, (value - np.interp(doping, warmer, gap)) / np.hypot(error, np.interp(doping, warmer, noise)), 1.5)
    limit, error, _, distances = checks.against_limit()
    number("At $T=0.1t$ the second value is the larger one, {2.57}({36}), and we take it as the limit.", limit, 100 * error)
    words("At $T=0.1t$ the second value is the larger one", 0.1, next(r["value"] for r in read("structure_factor.csv") if (r["T"], r["qx"]) == (0.1, 2.79)) - total[0], 1)
    number("The cloud with a doping of {11.8}% lies above it by {1.6} to {4.0} times the combined error.", largest[2], *distances[:2])
    number("the limit changes by {17}%, and the difference is {1.5} to {2.7} times the error", 100 * checks.against_limit()[2] / limit, *distances[2:])
    number("With an error of {1.4} percentage points, as for its point at $T=0.15t$", 100 * expansion(0.15, 2)[3, 0])
    magnetization = [value for value, *_ in checks.alternating_disk()]
    words("The cloud with a doping of 14.3% is compatible with it.", 0, magnetization[3] / (limit + error), 1)
    words("at a doping of 10% its value would be about 5", 4.7, magnetization[2] * np.exp(checks.disk_slope() * (0.1 - largest[2] / 100)), 5.3)
    number("In our normalization it is {2.41}({4}) at $T=t/16$ and {1.88}({7}) in the ground state.", *(4 / 3 * x for x in (1.81, 3, 1.41, 5)))   # 1.81(3) and 1.41(5) are quoted
    words("The first value is lower than that of the cloud with a doping of 11.8% and close to that of the cloud with 14.3%.", 0, abs(4 / 3 * 1.81 - magnetization[3]), 0.2)
    number("give {1.87}({5}) with $D=16$ and {1.97}({5}) with $D=20$ for all 64 sites", *(4 / 3 * x for x in (1.404, 3.6, 1.479, 3.4)))   # from the output of the calculation
    number("The state before the optimization gives {1.91}({5}), so this agreement does not test the optimization.", *(4 / 3 * x for x in (1.435, 3.9)))
    words("the alternating order was stronger than in the ground state", 3, (1.81 - 1.41) / np.hypot(0.03, 0.05), 10)
    words("its value at 10% has a large error", 0.25, expansion(0.1, 2)[2][0] / series[2][0], 0.6)

    # Tensor network with holes, Figs. 1 to 3
    def misses(state, d2):
        return [x[0] for x in excess(network_points([state], d2), 0, d2)]

    full, half, random = ({d2: average(*excess(network_points(network(start=start, **LARGE), d2), 0, d2)) for d2 in DISTANCES} for start in STARTS)
    for value, error in (full[2], half[2], random[2]):
        words("On 16 × 16 sites all three starts give a stronger correlation than the approximate simulation at the distance √2 (Fig. 2a).", 3, value / error, 20)
    for d2 in (4, 5):
        words("With half-filled stripes it is much smaller than with full ones at the distances 2 and √5", 0, half[d2][0] / full[d2][0], 0.5)
    for d2 in far:
        words("With random holes it is less than half as large as with full stripes at all three distances", 0, random[d2][0] / full[d2][0], 0.5)
    words("and the correlation between nearest neighbours is too weak", 5, -random[1][0] / random[1][1], 15)
    for region in (3, 5):
        for d2 in DISTANCES:
            words("Averaged over the dopings, they agree with the experiment at all four distances.", 0, abs(full[d2][0] - mean[region, 0, d2][0]) / np.hypot(full[d2][1], mean[region, 0, d2][1]), 1.2)
    separated = {(start, d2): (share, same[0], opposite[0]) for start, d2, share, same, opposite in stripes()}
    for d2 in (4, 5):
        (share, same, opposite), (more, similar, lower) = separated["full stripes", d2], separated["half-filled stripes", d2]
        words("The averages differ because half-filled stripes separate more pairs, and because these pairs have a lower correlation.", 0.05, more - share, 0.5)
        words("The averages differ because half-filled stripes separate more pairs, and because these pairs have a lower correlation.", 0.02, min(same - opposite, similar - lower), 0.1)
        words("On the same side the two starts give similar values at the distances 2 and √5.", 0, abs(similar - same), 0.006)
        words("The approximate simulation gives stronger correlations at the lower doping.", 0.3, checks.lower_doping(d2)[1], 0.5)
    number("which is {12.9}% for half-filled stripes and {14.2}% for full ones", *(100 * network(start=start, n_up=112, **LARGE)[0]["doping"] for start in (STARTS[1], STARTS[0])))
    number("This makes up {47}% of the difference between the two excesses at the distance 2 and {37}% at √5.", *(100 * checks.lower_doping(d2)[1] for d2 in (4, 5)))
    energies = [min(s["energy_per_site"] for s in network(start=start, n_up=112, **LARGE)) for start in STARTS]
    words("Full stripes have the lowest energy of the three", 0.005, min(energies[1:]) - energies[0], 0.05)
    for start, text in zip(STARTS, ("−{0.7242}({3}) with full stripes", "−{0.7116}({3}) with half-filled stripes", "−{0.7076}({5}) from random holes"), strict=True):
        state, = network(start=start, n_up=112, **LARGE)
        number(text, -state["energy_per_site"], 1e4 * state["energy_err"])
        words("so all of them lie clearly above that value", 0.004, state["energy_per_site"] + 0.72917, 0.03)
    small = {(s["D"], s["preparation"]): s for s in network(start="full stripes", lattice="8x8")}
    best, = network(**SMALL)
    for D in (16, 20):
        before, after = (small[D, preparation] for preparation in ("simple_update", "optimized"))
        for text in ("On 8 × 8 sites we lowered the energy further.", "come from a fast method that does not reach the lowest energy possible for this $D$"):
            words(text, 0.002, before["energy_per_site"] - after["energy_per_site"], 0.01)
        for d2 in far:
            words("Away from the edge, the excess of full stripes then becomes smaller at all three distances.", 0, misses(before, d2)[0] - misses(after, d2)[0], 0.02)
        value, error = checks.against_series(network_points([after], 2), 2)
        curve = simulation("CP-AFQMC", 0, 2, np.array([after["doping"], 0.141, 0.21]))
        bend = np.interp(after["doping"], (0.141, 0.21), curve[1:]) - curve[0]   # straight lines between the points of the series overestimate a convex curve
        words("The correlation is then lower than in the series expansion, by one to two times the error.", 1, -(value[0] + bend) / error[0], 2.2)
        words("The correlation is then lower than in the series expansion, by one to two times the error.", 1, -value[0] / error[0], 2.2)
    for d2, low in ((2, 0.02), (4, 0.002), (5, 0.001)):   # the simulation at the doping of the edge sites alone is an upper limit for these pairs
        for *_, value, error, doping, reference in checks.edge_pairs(d2):
            words("because pairs at the edge are correlated more strongly than their low doping explains", low, value - reference, 0.04)
            words("Their doping is higher than that of the edge sites alone, which is 8% to 9%.", 0.08, doping, 0.0905)
    edge = list(checks.edge_pairs(2))
    number("At the distance √2 these are {48} of the {98} pairs, and their correlation is +{0.097}({4}), +{0.113}({4}) and +{0.106}({5}) in the order of the states.",
           *edge[0][:2], *(x for e in edge for x in (e[2], 1e3 * e[3])))
    number("But even at this low doping the approximate simulation gives only +{0.075} to +{0.082}.", min(e[5] for e in edge), max(e[5] for e in edge))
    everywhere, middle = ([network(region=region, state=name)[0] for name in WHOLE] for region in ("all", "center"))
    inner6 = [small[16, "simple_update"], small[16, "optimized"], best]
    for state in everywhere:
        words("If all 64 sites are averaged, the excess of full stripes at the distance √2 is about 0.02", 0.0175, misses(state, 2)[0], 0.025)
    for before, after in ((everywhere[0], everywhere[1]), (everywhere[0], everywhere[2])):
        change = misses(after, 2)[0] - misses(before, 2)[0]
        words("and the optimization does not reduce it", -1, change / np.hypot(before["spin"][2][1], after["spin"][2][1]), 3)
        for d2 in (4, 5):
            words("Over all sites it lowers the excess at the distances 2 and √5, but not at √2.", 1.5, (misses(before, d2)[0] - misses(after, d2)[0]) / np.hypot(before["spin"][d2][1], after["spin"][d2][1]), 5)
    for states, distances, text in ((inner6, far, "On the inner 6 × 6 sites the optimization lowers the excess at all three distances beyond nearest neighbours"),
                                    (middle, (2, 4), "and on the inner 4 × 4 sites at √2 and 2")):
        for after in states[1:]:
            for d2 in distances:
                words(text, 0.004, misses(states[0], d2)[0] - misses(after, d2)[0], 0.02)
    for state in middle:
        words("while √5 is close to zero before and after", 0, abs(misses(state, 5)[0]), 0.003)
    for wide, normal, narrow in zip(everywhere, inner6, middle, strict=True):
        words("The holes collect in the middle, so the doping of a region grows when the region becomes smaller", 0.01, min(narrow["doping"] - normal["doping"], normal["doping"] - wide["doping"]), 0.05)
        words("at the distance √2 their excess changes more with the region of the average than with the optimization",
              1.5, (misses(wide, 2)[0] - misses(narrow, 2)[0]) / (misses(inner6[0], 2)[0] - misses(best, 2)[0]), 4)
    first, last = misses(small[16, "simple_update"], 2)[0], misses(best, 2)[0]
    removed = 1 - last / first
    words("the optimization and a larger $D$ together remove about two thirds of it (Fig. 3d)", 0.58, removed, 0.75)
    number("the points fall from {0.012} to {0.004} when the bonds become larger and the tensors are optimized", first, last)
    before, after = (network(start="random holes", lattice="8x8", D=16, preparation=p)[0] for p in ("simple_update", "optimized"))
    for state, preparation in ((before, "simple_update"), (after, "optimized")):
        for d2 in (2, 5):
            words("Random holes give a larger excess than full stripes at the distances √2 and √5", 0.003, misses(state, d2)[0] - misses(small[16, preparation], d2)[0], 0.03)
    words("but the energy of this state is much higher", 0.008, after["energy_per_site"] - best["energy_per_site"], 0.02)
    plain = [s for start in STARTS for s in network(start=start, preparation="simple_update")]
    changes = [abs(misses(b, d2)[0] - misses(a, d2)[0]) for a in plain for b in plain for d2 in DISTANCES
               if a["state"].split("_")[0] == b["state"].split("_")[0] and a["D"] < b["D"]]
    words("a larger $D$ changes the excess by less than 0.01", 0, max(changes), 0.01)
    starts = [[misses(s, d2)[0] for d2 in DISTANCES] for start in STARTS for s in network(start=start, n_up=112, **LARGE)]
    words("while the start changes it by up to 0.02", 0.0195, np.ptp(starts, axis=0).max(), 0.0245)
    shares = [checks.mean_spins(network(start=start, **LARGE))[:, 1:] for start in STARTS]
    number("this product makes up {52}% to {74}% of the correlation at the distances √2, 2 and √5 for full stripes, {42}% to {53}% for half-filled stripes and {46}% to {50}% for random holes",
           *(100 * f for x in shares for f in (x.min(), x.max())))
    words("this product makes up between 40% and 75% of the correlation beyond nearest neighbours", 0.4, min(x.min() for x in shares), 0.45)
    words("this product makes up between 40% and 75% of the correlation beyond nearest neighbours", 0.7, max(x.max() for x in shares), 0.75)
    number("With $D=12$ it reaches {90}%.", 100 * max(checks.mean_spins(network(start=start, lattice="16x16", D=12))[:, 1:].max() for start in STARTS[:2]))
    rest = [checks.mean_spins(s)[:, 1:] for s in (network(**SMALL), network(start="no holes", lattice="12x12", D=16))]
    number("on 8 × 8 sites it is {33}% to {48}%, and without holes {73}% to {84}%", *(100 * f for x in rest for f in (x.min(), x.max())))
    number("by {0.035}, {0.013}, {0.009} and {0.007} at the four distances", *np.negative(checks.subtracted(*network(start="full stripes", n_up=112, **LARGE))))
    stripes16, = network(start="full stripes", n_up=112, **LARGE)
    number("For full stripes the difference is {0.0049}({4}).", stripes16["energy_per_site"] + 0.72917, 1e4 * np.hypot(stripes16["energy_err"], 0.00025))
    number("and ours is only {0.0010}({3}) higher", stripes16["energy_per_site"] + 0.7252, 1e4 * np.hypot(stripes16["energy_err"], 0.0001))   # −0.7252(1) was read from a graphic
    words("the same weight changes it by less than 0.002", 0, max(abs(v) for values in checks.positions().values() for v in values), 0.002)

    # Tensor network without holes
    coarse, fine = ({region: network(region=region, lattice="12x12", D=D)[0] for region in ("interior", "all")} for D in (12, 16))
    inner = (1, 2, 4, 5, 8)
    for d2 in inner:
        difference, error = half_filled(fine["interior"], d2)
        words("With $D=16$ the tensor network reproduces them within the errors on the sites away from the edge.", 0, abs(difference) / error, 1.2)
    number("agree with the exact ones to within {0.004} at all five distances of the inner region", max(abs(half_filled(fine["interior"], d2)[0]) for d2 in inner))
    number("With $D=12$ they are too weak by up to {0.019}.", max(-half_filled(coarse["interior"], d2)[0] for d2 in inner))
    number("If all sites are averaged, nearest neighbours differ by {0.019} even with $D=16$", half_filled(fine["all"], 1)[0])
    for d2 in DISTANCES:
        for text in ("because pairs at the edge are correlated more strongly.", "Without holes we see such an effect of the edge only between nearest neighbours."):
            words(text, 0.01 if d2 == 1 else 0, abs(fine["all"]["spin"][d2][0] - fine["interior"]["spin"][d2][0]), 0.03 if d2 == 1 else 0.002)

    # Methods, checks and limits
    for holes in 144 * published("CP-AFQMC", 0, 1)[0]:
        if 0 < holes < 0.21 * 144:   # one full stripe along the lattice has 12 holes
            words("For dopings below 21% its numbers of holes do not fit full stripes on this lattice.", 1, min(holes % 12, 12 - holes % 12), 6)
    for region in (4, 5):
        for d2 in far:
            words("They show the same excess.", -1, (mean[region, 0, d2][0] - mean[3, 0, d2][0]) / mean[3, 0, d2][1], 1)
    number("Our conversion gives the published dopings to within {0.0002} for the smallest disk.", checks.conversion()[0])
    spread = checks.possible_spread()
    effect = checks.varying_doping(spread)
    shares = [value / mean[3, 0, d2][0] for d2, value in zip(far, effect[1:], strict=True)]
    for share in shares[:2]:
        words("it could explain about a tenth of the excess at the distances √2 and 2", 0.05, share, 0.13)
    words("and almost a third at √5", 0.27, shares[2], 0.333)
    number("Beyond nearest neighbours this is {9}%, {11}% and {30}% of the mean excess.", *(100 * share for share in shares))
    number("would raise its value by {12}%", 100 * (checks.varying_disk(spread) - 1))
    first, *others = (abs(v) for v, _ in checks.half_filling()[1])
    number("There it agrees with the exact one to {0.008} between nearest neighbours and to {0.002} at the other distances.", first, max(others))
    counts = {size: sorted({round(state["n_up"] + state["n_down"]) for start in STARTS for state in network(start=start, lattice=size)}) for size in ("8x8", "16x16")}
    number("Those with 8 × 8 sites contain {56} atoms and those with 16 × 16 sites {208}, {224} or {240} atoms", *counts["8x8"], *counts["16x16"])
    for (difference, error), text in zip(checks.ground_state(), ("−{0.009}({3})", "−{0.003}({4})", "+{0.014}({4})", "+{0.004}({2})"), strict=True):
        number(text, abs(difference), 1e3 * error)
    for score in scores():
        words("mean difference, simulation minus experiment", -0.03, score[-1], 0)

    # README.md and AGENTS.md. Most of the values were calculated above.
    for k, d2 in enumerate(far, 1):
        for text in ("At the next three distances it is weaker than the experiment.", "At the distances √2, 2 and √5 it is weaker than the experiment."):
            words(text, 1.5, significance["3"][k][1], 5)
        words("Agrees between nearest neighbours.", 0, significance["3"][0][1], 1)
    for text in ("It shows that the constrained-path result is too weak at the distance √2, and for dopings below 10% also at the distances 2 and √5.",
                 "At T = 0.25t the exact simulation is stronger than the approximate one at the distance √2, and at the distances 2 and √5 for dopings of 6% and 9%.",
                 "At T = 0.25t the published exact simulation exceeds the approximate one at √2 by four times the error. "
                 "At the distances 2 and √5 it does so at dopings of 6% and 9%, and above 13% its errors are too large to tell."):
        words(text, 3.5, np.divide(*exact[0.25, 2]), 4.5)
        for d2 in (4, 5):
            low, high = np.split(np.divide(*excess(checks.exact_points(d2), 0.25, d2)), [2])
            words(text, 1.5, min(low), 5)
            words(text, 0, max(np.abs(high)), 1.5)
    for d2 in DISTANCES:
        for text in ("Agrees with a measurement on warmer atoms at $T=0.25t$.", "There the experiment with warmer atoms agrees with the exact simulation.", "which agrees with a measurement on warmer atoms",
                     "and agrees with the exact one within two error bars"):
            words(text, 0, np.divide(*hot[0.264, d2]), 2)
    for text in ("At √2 it shows that the constrained-path result is too weak.",
                 "At T = 0.1t the series expansion agrees with the experiment at the distances 1 and √2 and lies above the approximate simulation at √2."):
        words(text, 3, np.divide(*series[2]), 6)
    words("has the same mean excess at √2 as the experiment and none between nearest neighbours", 0, abs(series[2][0] - mean[3, 0, 2][0]), 0.005)
    words("has the same mean excess at √2 as the experiment and none between nearest neighbours", 0, abs(np.divide(*series[1])), 1)
    words("all dopings would have to be about three percentage points lower", 2.5, -100 * checks.shift(3, 2)[0], 3.5)
    words("make a statistical fluctuation unlikely", 3, significance["3"][1][1], 10)
    for d2 in inner:
        for text in ("With large bonds it reproduces the exact correlations without holes, away from the edge.", "reproduces the exact correlations without holes for a bond dimension of 16 and away from the edge"):
            words(text, 0, np.divide(*np.abs(half_filled(fine["interior"], d2))), 1.2)
    for size in ("8x8", "16x16"):
        lowest = min((s["energy_per_site"], s["start"]) for start in STARTS for s in network(start=start, lattice=size, D=16) if s["n_up"] in (28, 112))
        for text in ("Those with the lowest energy have stripes.", "The states with the lowest energy have stripes"):
            words(text, 1, lowest[1] == "full stripes", 1)
    for text in ("and full stripes, averaged over the dopings, agree with the experiment at all four distances",):
        for d2 in DISTANCES:
            words(text, 0, abs(full[d2][0] - mean[3, 0, d2][0]) / np.hypot(full[d2][1], mean[3, 0, d2][1]), 1.2)
    words("and with a larger $D$ about two thirds of it disappear (Fig. 3d)", 0.58, removed, 0.75)
    words("In the average over all 64 sites it does not shrink.", -1, (misses(everywhere[2], 2)[0] - misses(everywhere[0], 2)[0]) / np.hypot(everywhere[0]["spin"][2][1], everywhere[2]["spin"][2][1]), 3)

    # supplementary/checks.md
    number("and our values agree to within {0.0006}", checks.conversion()[1])
    number("The mean of the six constants is −{0.00001}({119})", -checks.variation()[0], 1e5 * checks.variation()[1])
    number("the share of sites with one atom would vary by {0.035}", spread)
    number("by {0.002}, {0.003}, {0.003} and {0.005} at the four distances", *effect)
    lowest, differences = checks.half_filling()
    number("and its lowest doping is {0.0051}", lowest)
    number("−{0.0083}({14}), −{0.0006}({13}), +{0.0020}({8}) and +{0.0012}({18}) at the four distances", *(x for v, e in differences for x in (abs(v), 1e4 * e)))
    against = {d2: excess(expansion(0.25, d2), 0.25, d2, "DQMC") for d2 in DISTANCES[:2]}
    clouds = {d2: checks.against_series(measured(3, d2), d2) for d2 in DISTANCES[:2]}

    def signed(values, errors):
        return [printed(v, e) for v, e in zip(values, errors, strict=True)]

    for text, values in (("{}, {} and {} between nearest neighbours", signed(*against[1])), ("{}, {} and {} at the distance √2", signed(*against[2])),
                         ("{}, {}, {} and {} between nearest neighbours", signed(*clouds[1])), ("{}, {}, {} and {} at the distance √2", signed(*clouds[2]))):
        claims.row(text.format(*values), "supplementary/checks.md, series expansion")
    before, after = ([small[D, preparation] for D in (16, 20)] for preparation in ("simple_update", "optimized"))
    large, first, second = (signed(*checks.against_series(network_points(states, 2), 2)) for states in (network(start="full stripes", **LARGE), before, after))
    claims.row("is {}, {} and {} for 16 × 16 sites and $D=16$".format(*large), "supplementary/checks.md, tensor network minus series")
    claims.row("it is {} and {} after the evolution and {} and {} after the optimization".format(*first, *second), "supplementary/checks.md, tensor network minus series")
    number("reach −{0.6983}({2}) with $D=16$ and −{0.6984}({3}) with $D=20$", *(x for s in after for x in (-s["energy_per_site"], 1e4 * s["energy_err"])))

    # The table of claims in the README.md of this folder
    table = {(label, temperature): results for label, temperature, _, results in excesses()}
    for label, temperature, text in (("Experiment, disk with radius 3", "0 to 0.1", "| {}, {}, {}, {} | measured values and published simulation |"),
                                     ("Exact simulation", "0.25", "| {}, {}, {}, {}. The rows of the single dopings"), ("Series expansion", "0.1", "| {}, {} at the distances 1 and √2 |")):
        claims.row(text.format(*(printed(*x) for x in table[label, temperature] if x)), "README.md of the code")
    stripes16, stripes8 = (printed(*table[f"Tensor network, full stripes{label}", "0"][1]) for label in ("", ", optimized, 8 × 8 sites"))
    claims.row(f"for full stripes {stripes16} at √2 on 16 × 16 sites, but {stripes8} on 8 × 8 sites after the optimization", "README.md of the code")
    number("| −{0.008} between nearest neighbours, −{0.032} and −{0.030} at √2 and 2 |", *(-checks.shift(3, d2)[0] for d2 in (1, 2, 4)))
    number("{2.24}({10}) for the site itself and the distances 1 and √2, {2.15}({24}) for all distances", near[0], 100 * near[1], total[0], 100 * total[1])

    print("Not recomputed here: numbers and statements quoted from the papers (U, the camera, the temperatures of the measurements, published energies,",
          "structure factors of T. Wang), judgements in words, and numbers from the output of the tensor network that is not part of this folder (size of the",
          "boundary, columns of the stripes, the run that was left out, the alternating order of all 64 sites, the region of the average on 16 × 16 sites).")
    return claims.finish()


if __name__ == "__main__":
    sys.exit(main())
