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
from compare import MOMENT, T0, U, measured, predictions, published, published_moment, score, source, spins, staggered, virtual_hops
from fig01_correlations import LINES
from fig02_temperature import SIMULATED, moment_curves, neighbour_curves
from fig03_boundaries import curves
from table01_scores import OWN, lines, scores


def main():
    claims = Claims()
    number, words = claims.number, claims.words
    d2, value, error = measured()
    y = predictions(d2)
    d, common, near, far = np.sqrt(d2), np.isfinite(y["hubbard"]), d2 <= 9, d2 >= 36
    spin, hops, exact = (y[t] for t in LINES)
    scan, moment, temperature = read("thermometer.csv"), source("moment")[0], source("temperature")[0]
    for line in lines():
        claims.row(line, "Table 1")

    # Fig. 1 and Table 1
    results = {t: scores(t, T0) for t in LINES}
    total, within, *_ = results["heisenberg"][0]
    _, corrected, change, mean = results["dressed"][0]
    known, simulated, *_ = results["hubbard"][1]
    words("the correlations at the published temperature are too strong at every distance", 0, min(spin - value), 1)
    number("At the published temperature it is too strong at all {36} distances", (spin > value).sum())
    number("too strong at all {36} distances and lies within the error bar at {2} of them. With virtual hops it lies within the error bar at {26} (Table 1)", total, within, corrected)
    number("The published simulation lies within the error bar at {22} of its {26} distances.", simulated, known)
    number("The simulation of the Hubbard model was published for {26} distances", common.sum())
    words("A first correction for these virtual hops removes most of the difference.", 0, change / results["heisenberg"][0][2], 0.5)
    words("Agrees at most distances at the published temperature. The correction is too large at short distances.", 0.6, corrected / total, 1)
    words("above all for nearest neighbours", 0, abs(hops - value)[0] / (spin - value)[0], 0.1)
    words("It agrees best (Table 1).", 0, results["hubbard"][1][2] / min(results[t][1][2] for t in ("heisenberg", "dressed")), 0.7)
    number("The typical error bar is {0.019}.", np.median(error))
    number("theories at the published temperature $T={0.046}t$", temperature["value"])
    words("for all distances up to nine sites", 9, d.max(), 9)
    loss = 1 - hops / spin
    words("the loss is nearly the same at all larger distances", 0, np.ptp(loss[d2 >= 8]), 0.01)
    words("To lowest order in $t/U$ it amounts to about a quarter.", 0.2, loss[d2 >= 8].mean(), 0.3)
    for extreme in (min, max):
        words("To lowest order in t/U, virtual hops weaken all correlations in the images by about a quarter", 0.2, extreme(loss), 0.3)
    warm = published(0.25)
    words("At this temperature the calculated correlations nearly vanish at a distance of eight sites.", 0, warm[61] / published(0)[61], 0.05)

    # Fig. 2
    own, upper = checks.thermometers()["heisenberg"][0], temperature["value"] + temperature["err_hi"]
    number("because the moment contains {18} of its {26} distances", (common & (d2 <= 36)).sum(), common.sum())
    number("With spins only it is $T={0.15}t$", own)
    number("With spins only, the staggered moment gives T = {0.15}t.", own)
    words("about three times the published value and outside its error bar", 2.8, own / T0, 3.5)
    words("about three times the published value and outside its error bar", 1.3, own / upper, 2)
    at_own = predictions(d2, OWN)["heisenberg"]
    count = scores("heisenberg", OWN)[0]
    number("At this temperature the theory agrees with the experiment at {28} of the {36} distances", count[1], count[0])
    number("At this temperature the theory lies within the error bar at {28} of {36} distances", count[1], count[0])
    words("At about three times this temperature, the theory with spins only agrees at most distances as well.", 0.6, count[1] / count[0], 1)
    words("no worse than the theory with virtual hops at the published temperature", corrected, count[1], total)
    deviation = np.sort(np.abs(at_own - value) / error)[::-1]
    for text in ("Then only nearest neighbours and the empty sites in the images show the virtual hops.", "At $T=0.15t$ only nearest neighbours clearly disagree.",
                 "At T = 0.15t the Heisenberg model with spins only agrees at most distances as well, except for nearest neighbours."):
        words(text, 0, deviation[1], 2)
    words("the moment at this temperature is too small by nearly three error bars", 2.75, (moment["value"] - published_moment(OWN)) / moment["err_lo"], 3)
    for theory in ("heisenberg", "hubbard"):
        cold = [c for t, c in zip(*neighbour_curves()[theory]) if t <= 0.1]
        words("their correlation hardly depends on the temperature as long as the atoms are cold", 0, max(cold) / min(cold) - 1, 0.03)
    distance = [(c - value[0]) / error[0] for c in neighbour_curves()["heisenberg"][1]]
    words("With spins only it is too strong by more than two error bars at all temperatures in Fig. 2", 2, min(distance), 7)
    words("and by about six at $T=0.15t$", 5.5, (at_own[0] - value[0]) / error[0], 6.5)
    words("the correlation of nearest neighbours is still too strong by about six error bars", 5.5, (at_own[0] - value[0]) / error[0], 6.5)
    t, corrected_moment = moment_curves()["dressed"]
    words("With virtual hops the theory stays below this value", 0, max(corrected_moment) / moment["value"], 1)
    number("is within the error bar for all $T<{0.086}t$", checks.thermometers()["dressed"][2])
    words("was calculated at four temperatures in **b**", 4, len(SIMULATED), 4)

    # Fig. 3
    words("The theory with virtual hops overcorrects. At all six distances up to three sites", 6, near.sum(), 6)
    words("At all six distances up to three sites, it lies below the exact simulation and below the experiment.", 0, min((exact - hops)[near].min(), (value - hops)[near].min()), 1)
    empty = 100 * (1 - virtual_hops(spins(T0))[10, 10]), 100 * (1 - source("on_site")[0]["value"])
    number("It also predicts that {14}% of the sites look empty, whereas the images show {11}%.", *empty)
    empty_part, nearest_part, _, distant_part = checks.causes()
    for spin_state, higher_orders in (empty_part, nearest_part):
        words("This explains the deviations for empty sites and nearest neighbours.", -0.2, spin_state / higher_orders, 0.05)
    words("This matters more at larger distances.", 5, distant_part[0] / distant_part[1], 100)
    squares, same = curves()
    short, long = squares <= 9, squares >= 36
    words("Up to three sites the theory lies below the published simulation at the same temperature and repulsion.", 0.01,
          min((same[k] - same["dressed"])[short].min() for k in ("open", "periodic")), 0.03)
    words("an edge weakens the correlations at large distances (Fig. 3)", 0, max((same["open"] / same["periodic"])[long]), 0.85)
    gap = same["open"] - same["dressed"]
    k = np.argmax(gap < 0)
    words("around six sites the two errors cancel", 5.5, np.sqrt(np.interp(0, -gap[k - 1:k + 1], squares[k - 1:k + 1])), 6.5)
    words("this theory is too weak at short and too strong at large distances", -0.03, (hops - value)[near].mean(), -0.01)
    words("this theory is too weak at short and too strong at large distances", 0.01, (hops - value)[far].mean(), 0.03)
    words("although its mean difference nearly vanishes (Table 1)", 0, abs(mean), 0.003)
    estimates = [e for sites in (144, 256) for e in checks.edge(sites)]
    words("the numbers of distances in Table 1 depend strongly on it", 10, max(abs(after - before) for *_, scored in estimates for before, after, _ in scored), 26)
    words("With the edge of 12 × 12 sites, spins only can even agree at more distances than virtual hops.", 1, max(s[1] - h[1] for *_, (s, h) in estimates[:2]), 26)
    words("distinguishes the two theories in every case", 5, min(s[2] for *_, (s, _) in estimates), 10)
    words("distinguishes the two theories in every case", 0, max(abs(h[2]) for *_, (_, h) in estimates), 1)
    words("The correlation of nearest neighbours changes by at most a third of its error bar", 0, max(abs(shift) for shift, *_ in estimates) / error[0], 1 / 3)
    words("Beyond six sites even the simulation with an edge lies slightly above the experiment on average.", 0, np.nanmean((exact - value)[far]), np.median(error))

    # Mixtures of states of independent atoms
    q, highest = bound.experiment()
    number("$C(1)+C(\\sqrt2)/2$ is at least $-{0.190}$. The measured value is $-{0.239}$", bound.BOUNDS[5] / 3000, -q)
    words("it stays below the limit even at the ends of both error bars", -1, highest, -bound.BOUNDS[3] / 3000)
    failed = [bound.check(radius, a - s)[1] for radius, a in bound.BOUNDS.items() for s in (0, 1)]
    words("The proof is in [supplementary/bound.md](../supplementary/bound.md).", 0, failed[0] + failed[2], 0)
    words("With a constant that is smaller by 0.2% the numerical part of the proof fails.", 1, min(failed[1], failed[3]), 100)
    words("With a constant that is smaller by 0.2% the numerical part of the proof fails.", 0.15, 100 / bound.BOUNDS[5], 0.25)

    # Methods, checks and limits
    number("the mean of the same product over the {113} displacements", MOMENT.sum())
    number("and {26} temperatures up to $T={0.25}t$", len(scan), max(r["T"] for r in scan))
    number("shrink by the factor $1-16w={0.77}$", 1 - 16 / U**2)
    number("with the error interval from {0} to {0.102}", temperature["value"] - temperature["err_lo"], upper)
    largest = {k: max(row[k] for row in checks.sampling().values()) for k in ("mc_se", "shift", "direct", "size")}
    words("The numerical errors of our calculations are at most a fifth of the error bars.", 0, max(largest.values()), 0.2)
    words("no correlation in Fig. 1 changes by more than a fifth of the error bar", 0, largest["size"], 0.2)
    for last_term, text, low, high in ((True, "falls by a factor of about 16 when $U$ is doubled", 14, 17), (False, "falls only by a factor of about five", 4.3, 5.7)):
        errors = [checks.four_sites(u, last_term) for u in (20, 40, 80)]
        for ratio in (errors[0] / errors[1], errors[1] / errors[2]):
            words(text, low, ratio, high)
    for nearest in checks.nearest_at_low_temperature():
        number("at the lowest temperatures is $-{0.4463}$", -nearest)
    counts = [score(staggered(virtual_hops(spins(T0), u), d2), value, error)[1] for u in (8, 8.5)]
    number("With $U=8t$ or $U=8.5t$ in the formula for the virtual hops, the theory agrees at {26} or {27} distances.", *counts)
    number("the theory with spins only agrees at {8} distances and the theory with virtual hops at {28}", *(scores(t, 0.1)[0][1] for t in ("heisenberg", "dressed")))
    number("Of the {26} common distances they agree at {17} and {18}.", common.sum(), *(scores(t, 0.1)[1][1] for t in ("hubbard", "dressed")))

    print("Not recomputed here: numbers quoted from the paper (177 snapshots, 50 microseconds, U = 8.3(2)t, earlier temperatures) and the cost of the samples.")
    return claims.finish()


if __name__ == "__main__":
    sys.exit(main())
