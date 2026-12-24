"""Recompute the numbers of the report from the tables in data/ and compare them with the printed ones.

usage: check_claims.py

Every line below quotes the report, README.md or AGENTS.md. The check fails if the text has changed, if a calculated value does
not round to the number in braces, or if a statement in words leaves the limits that are printed with it.
"""
import sys

import numpy as np

import table01_deviations as tables
from checks import (DETECTION, TEN, amplitude_bias, best_contrast, central_ions, central_pairs, central_pairs_on_the_sine, chains, column, common_drift, compatible, coupling_axes,
                    delay, left_after_detection, rows)
from common import Claims, read
from compare import SPINS, at, dmrg_ten_ions, in_time, ramp_up, select, variational_ten_ions
from uniform_crossings import lowest

STRONG = {("3a", 7): 2, ("3d", 6): 4, ("3e", 6): 4, ("3h", 6): 16, ("3i", 6): 16}  # figure and coupling: number of ions
WEAK = {("3a", 2): 2, ("3d", 1): 4, ("3e", 1): 4, ("3h", 1): 16, ("3i", 1): 16}


def ratio(theory, **chosen):
    """Measured over calculated values."""
    points = rows(theory, **chosen)
    return column(points, "value") / column(points, "prediction")


def rise(n, level=0.15):
    """Coupling at which the correlation of the central ions reaches `level`: measured, and calculated for three trap frequencies."""
    def reach(ratio, c):
        k = np.argmax(c >= level)
        return float(np.interp(level, c[k - 1:k + 1], ratio[k - 1:k + 1]))

    yield reach(*(select("measured.csv", "g_over_gc", "value", figure="2f", n_ions=n) / [[1], [n**0.25]]))
    for k, shift in (("C", 0), ("C_minus", -0.3), ("C_plus", 0.3)):
        yield reach(*(select("two_ions.csv", "g_over_gc", k) if n == 2 else select("qpt_exp_sizes_bands.csv", "g_over_gc", "C_center", n_sites=n, trap_shift_khz=shift)))


def main():
    claims = Claims()
    number, words = claims.number, claims.words
    comparison = read("comparison.csv")
    for line in tables.table1(comparison):
        claims.row(line, "Table 1")
    for line in tables.table2(comparison):
        claims.row(line, "Table 2")

    # the transition in the chain of ten ions
    ten = {theory: [r for r in rows(theory) if r["figure"] in TEN] for theory in ("dmrg", "variational", "published")}
    for theory in ("dmrg", "variational"):
        for text in ("If we allow it for every point separately, 41 of the 45 points are compatible with the calculation.", "If every point may have its own drift, 41 of the 45 points are compatible with both calculations."):
            words(text, 41, compatible(ten[theory]), 41)
    drift = {round(g, 2): line for g, *line in common_drift()}
    for text in ("With one drift for each coupling, at most 30 points agree.", "with one drift for each coupling at most 30 points agree."):
        words(text, 30, sum(pairs for pairs, _, _ in drift.values()), 30)
    best = [drift[g][1] for g in (4.57, 4.87, 5.01, 5.14, 5.26)]
    for text in ("The one that fits best grows with the coupling, so the measured correlations rise more slowly than the calculated ones.", "In a chain of ten ions the correlations rise near the predicted coupling, but more slowly",
                 "the correlations rise near the coupling that DMRG and the variational state predict, but more slowly.", "For ten ions the correlations rise more slowly than calculated",
                 "The correlations rise near the predicted coupling, but more slowly."):
        words(text, 0.01, min(np.diff(best)), 0.6)
        words(text, 0.25, best[-1] - best[0], 0.6)
    text = "At the two largest couplings no drift fits all pairs."
    words(text, 20, min(drift[5.38][2], drift[5.6][2]), 100)
    words(text, 0, max(squares for g, (_, _, squares) in drift.items() if g < 5.3), 9.5)
    for text in ("At larger couplings they rise, in the experiment as well as in the calculations.", "In a chain of ten ions the correlations rise near the predicted coupling, but more slowly", "The correlations rise near the predicted coupling, but more slowly."):
        words(text, 0.4, min(compatible([r for r in ten["dmrg"] if r["figure"] == f]) for f in TEN) / 9, 1)
        words(text, 3, min(column(p := [r for r in ten["dmrg"] if r["figure"] == f], "value")[-2:].min() / column(p, "value")[:2].max() for f in TEN), 100)
    words("Below 4.5 kHz all correlations are small.", 0, max(max(r["value"], r["prediction"]) for r in ten["dmrg"] if r["g_khz"] < 4.5), 0.05)
    critical = sorted({r["gc_mf_khz"] for r in read("variational_ten_ions.csv")})
    for text in ("The drift therefore moves the critical coupling by about 0.35 kHz (shaded areas).", "It moves the calculated transition by about 0.35 kHz."):
        words(text, 0.345, (critical[2] - critical[0]) / 2, 0.355)
    for text in ("if the trap frequency may drift by 0.3 kHz, which is too much to distinguish $1.03\\thinspace g_c$ from $g_c$.", "The data cannot distinguish a transition at 1.03 g_c from one at g_c."):
        words(text, 2, (critical[2] - critical[0]) / 2 / (0.03 * critical[1]), 10)
    dmrg, variational = {d: dmrg_ten_ions(d) for d in range(1, 6)}, {d: variational_ten_ions(d)[1] for d in range(1, 6)}
    apart = {(d, g): abs(c / at(dmrg[d], g) - 1) for d in dmrg for g, c in variational[d].T}
    for text in ("Above 5.2 kHz, DMRG and the variational state differ by at most 0.4% for all pairs.", "DMRG and the variational state agree with each other, except close to the transition.",
                 "The solid and the dotted line nearly coincide.", "Agrees with DMRG except close to the transition."):
        words(text, 0, max(v for (_, g), v in apart.items() if g > 5.2), 0.004)
    words("At 4.9 kHz the variational state is too low by a quarter for neighbours.", 0.23, 1 - at(variational[1], 4.8673) / at(dmrg[1], 4.8673), 0.27)

    # the decay with the distance
    largest = [ratio("dmrg", figure=f)[-2:] for f in TEN]  # the two largest couplings for the five pairs
    words("The central ions reach only half to two thirds of the calculated correlation", 0.5, min(largest[0]), 0.67)
    words("The central ions reach only half to two thirds of the calculated correlation", 0.5, max(largest[0]), 0.67)
    for text in ("whereas the two most distant pairs exceed it.", "At the two largest couplings the central ions are less correlated than calculated, and the two most distant pairs more."):
        words(text, 1.1, min(*largest[3], *largest[4]), 3)
    near, far = (rows("dmrg", figure=f)[-1] for f in ("2a", "2e"))
    measured = far["value"] / near["value"]
    error = measured * np.hypot(far["error"] / far["value"], near["error"] / near["value"])
    for text in ("At the largest coupling the most distant pair has {} of the correlation of the nearest pair, and {:.2f} in the calculation.", "At the largest one the most distant pair has {} of the correlation of the nearest pair, and {:.2f} in the calculation."):
        text = text.format(f"{measured:.2f}({100 * error:.0f})", far["prediction"] / near["prediction"])
        claims.report(text in claims.text, text, f"{measured:.4g} +- {error:.4g}")
    for text in ("The measured correlation thus decays more slowly with the distance.", "At the two largest couplings it decays even more slowly than calculated.", "At the two largest couplings the correlation of ten ions decays more slowly with the distance than calculated."):
        words(text, 2, min((a["value"] / b["value"]) / (a["prediction"] / b["prediction"]) for a, b in zip(rows("dmrg", figure="2e")[-2:], rows("dmrg", figure="2a")[-2:])), 10)
    for text in ("We estimate that this causes less than a quarter of the excess of the most distant pair.", "causes less than a quarter of the excess of the most distant pair."):
        words(text, 0, max(-amplitude_bias(r) / r["residual"] for r in rows("dmrg", figure="2e")[-2:]), 0.25)
    decay = [max(dmrg[5][1] / dmrg[1][1]), *(max(b[1] / a[1]) for a, b in zip(variational_ten_ions(1), variational_ten_ions(5)))]
    words("For all couplings up to 6 kHz and all drifts the calculated ratio stays below 0.22.", 0.2, max(decay), 0.22)

    # chains of different length
    for n in (2, 6, 10, 14, 16):
        measured, *calculated = rise(n)
        for text in ("In chains of six to 16 ions, the correlations between the spins rise where the calculations predict it, if the trap frequency may drift by 0.3 kHz.",
                     "For six to 16 ions the correlation rises where the calculations predict it, if the trap frequency may drift by 0.3 kHz.", "True for six to 16 ions if the trap frequency may drift by 0.3 kHz",
                     "In chains of six to 16 ions the correlations rise where the calculations predict it, if the trap frequency may drift by 0.3 kHz.") if n > 2 else ():
            words(text, min(calculated), measured, max(calculated))
        for text in ("For two ions it starts to rise at a smaller coupling.", "and for two ions the rise starts earlier.", "The correlation of two ions starts to rise at a smaller coupling than calculated.",
                     "Below the transition the correlation of two ions starts to rise at a smaller coupling than calculated.") if n == 2 else ():
            words(text, 0.8, measured, min(calculated) - 0.05)
    early = [r for r in rows("exact", figure="2f", n_ions=2) if 0.8 < r["g_over_gc"] < 1]
    for f in (min, max):
        words("Between 0.8 and $1.0\\thinspace g_c$ it is two to three times as large as calculated", 2, f(r["value"] / r["prediction"] for r in early), 3)
    words("which such a drift does not explain.", 0, min(r["value"] - r["error"] - r["high"] for r in early), 1)
    for text in ("Above $1.1\\thinspace g_c$ two ions have at least 90% of the calculated correlation", "Above $1.1\\thinspace g_c$ it reaches at least 90% of the calculated value.", "Above 1.1 g_c, two ions have at least 90% of the calculated correlation"):
        words(text, 0.9, min(central_pairs(sizes=(2,))), 1)
    for text in ("but the central ions of the chains with six to 16 ions only 35 to 81%.", "Above $1.1\\thinspace g_c$ the central ions of chains with six to 16 ions have 35 to 81% of its correlation.",
                 "Above $1.1\\thinspace g_c$ the central ions of chains with six to 16 ions have only 35 to 81% of our calculated correlation"):
        words(text, 0.345, min(central_pairs()), 0.355)
        words(text, 0.805, max(central_pairs()), 0.815)
    words("and 44 to 110% of the published one, which allows too few phonons.", 0.435, min(central_pairs(theory="published")), 0.445)
    words("and 44 to 110% of the published one, which allows too few phonons.", 1.095, max(central_pairs(theory="published")), 1.105)
    for text in ("At stronger coupling, the central ions of these chains are less correlated than calculated.", "At stronger coupling the central ions of these chains are less correlated than calculated",
                 "At stronger coupling, the central ions of longer chains are less correlated than calculated"):
        words(text, 0.3, max(central_pairs()), 0.9)
    beyond = [r for r in rows("variational", figure="2f", n_ions=6) if r["g_over_gc"] > 1.2] + rows("dmrg", figure="2a")[-1:]
    for text in ("The drift alone cannot explain the points for six ions above $1.2\\thinspace g_c$ and for ten ions at the largest coupling, which lie below the shaded areas.",
                 "The drift does not explain this for six ions above 1.2 g_c and for ten ions at the largest coupling"):
        words(text, 0.01, min(r["low"] - r["value"] - r["error"] for r in beyond), 1)
    longest = [r for _, r in central_ions(1.1, (14, 16))]
    for text in ("For 14 and 16 ions it could explain the difference, if the trap frequency was too high at every one of these points.", "but it could for 14 and 16 ions."):
        words(text, len(longest), compatible(longest), len(longest))
        words(text, -1, max(-r["residual"] + r["error"] for r in longest), 0)  # all points lie below the calculation, which a higher trap frequency lowers
    number("The error rates in the paper reduce the correlation of neighbours by {13} to {16}%", *(100 * d for d in DETECTION))
    words("which alone is not enough.", 0, max(central_pairs()), 1 - max(DETECTION))
    six = [left_after_detection(r) for ratio, r in central_ions(1.3, (6,))]
    others = [left_after_detection(r) for ratio, r in central_ions(1.1) if not (r["n_ions"] == 6 and ratio > 1.3)]
    last_ten = max(central_ions(1.1, (10,)), key=lambda point: point[0])[1]
    for text in ("Together with a drift that may differ from point to point it is enough for most points, but not for six ions above $1.3\\thinspace g_c$ and, by a little, for ten ions at the largest coupling.",
                 "Together with the errors of detection it would be enough for all points except those of six ions above 1.3 g_c and, by a little, ten ions at the largest coupling."):
        words(text, 2, min(six), 10)
        words(text, 1, left_after_detection(last_ten), 1.5)
        words(text, 1, sum(v > 1 for v in others), 1)
    words("For two ions the data lie near the ground state (blue) or above it.", -1.5, min(-r["residual"] / r["error"] for r in rows("exact", figure="2f", n_ions=2)), 10)
    words("In the longer chains they stay below the calculated curves at strong coupling.", 0.3, max(central_pairs()), 0.9)

    # the ramp of two ions
    two = {theory: rows(theory, figure="2f", n_ions=2) for theory in ("exact", "ramp")}
    ground, along = ({round(r["g_over_gc"], 2): r["prediction"] for r in two[t]} for t in ("exact", "ramp"))
    words("Along the ramp the exact evolution reaches less than half of the ground-state correlation at $1.22\\thinspace g_c$ (Fig. 2a)", 0.4, along[1.22] / ground[1.22], 0.5)
    evolution = read("two_ions_evolution.csv")
    for g in (1.33, 1.426):
        words("and at larger couplings a loss of coherence reduces it further", 0.7, np.interp(g, *ramp_up(0, "ramp with dephasing", coherence_ms=1)) / np.interp(g, *ramp_up(0)), 0.9)
    words("Even for two ions the ramp is thus too fast to stay in the ground state.", 0.3, min(along[g] / ground[g] for g in along), 0.5)
    deviations = {theory: np.abs(column(points, "residual")).mean() for theory, points in two.items()}
    for text in ("The measured correlation of two ions is nevertheless closer to the ground state", "For two ions the points are closer to the ground state than to the evolution along the ramp."):
        words(text, 1.5, deviations["ramp"] / deviations["exact"], 3)
    turns = [r for r in read("measured_ramp.csv") if r["step"] in (0, 10, 20)]
    for n in (2, 6, 10, 16):
        start, _, end = (r for r in turns if r["n_ions"] == n)
        words("The spins of the experiment do not return completely.", 2, (end["sz_mean"] - start["sz_mean"]) / np.hypot(end["error"], start["error"]), 10)
    _, middle, end = (r for r in turns if r["n_ions"] == 2)
    final = {c: [r["sz"] for r in evolution if r["run"] == run and r["trap_shift_khz"] == 0 and r["t_us"] in (1000, 2000) and (r["coherence_ms"] == c or run == "ramp")]
             for run, c in (("ramp", 0), ("ramp with dephasing", 1))}
    words("For two ions the spins come back close to their initial state", 0.7, -end["sz_mean"], 0.9)
    words("The exact evolution returns completely, although the state in between is not the ground state.", 0.995, -final[0][1], 1)
    words("A coherence time of the vibrations of about 1 ms explains the final value", 0, abs(final[1][1] - end["sz_mean"]) / end["error"], 1)
    words("but not the one at the turning point", 3, abs(final[1][0] - middle["sz_mean"]) / middle["error"], 10)

    # the evolution of two ions
    fast = rows("exact", figure="3a", g_khz=7)
    z, p, e, late = *(column(fast, k) for k in ("value", "prediction", "error")), column(fast, "t_us") >= 50
    for text in ("For about 0.3 ms the exact evolution has its minima and maxima at the right times", "the exact evolution of two ions has its minima and maxima at the measured times for about 0.3 ms."):
        words(text, 0, max(abs(delay(t)) for t in (0, 100, 200)), 4)
        words(text, 5, abs(delay(300)), 15)
    contrast = best_contrast(p, z, e)
    for text in ("but the measured oscillation is smaller by about 16%.", "The measured oscillation is smaller by about 16%"):
        words(text, 0.155, 1 - contrast, 0.165)
    weak = rows("exact", figure="3a", g_khz=2)
    weak_contrast = best_contrast(*(column(weak, k) for k in ("prediction", "value", "error")))
    for text in ("because at weak coupling the magnetization is smaller by 12%.", "of which most also appears at weak coupling."):
        words(text, 0.115, 1 - weak_contrast, 0.125)
    for text in ("After a sudden start at strong coupling, two ions follow the exact evolution with a smaller amplitude.", "After the sudden start at strong coupling two ions follow the calculation with a smaller amplitude.",
                 "After the sudden start at strong coupling, two ions follow the exact evolution with a smaller amplitude.", "At strong coupling, two ions follow the exact evolution with a smaller amplitude",
                 "For two ions the timing agrees, but the amplitude is smaller."):
        words(text, 0.9, np.corrcoef(p[late], z[late])[0, 1], 1)
    number("Only {56} of the {160} points lie within the error bars", sum(np.abs(p - z) <= e), len(z))
    words("At strong coupling the magnetization of two ions oscillates during the whole 0.4 ms.", 0.8, np.ptp(z[column(fast, "t_us") >= 300]), 2)

    # weak coupling
    spread, offset = [], []
    for (f, g), n in WEAK.items():
        curves = {t: column(rows(t, figure=f, g_khz=g), "prediction") for t in ("exact", "published", "variational", "harmonic") if rows(t, figure=f, g_khz=g)}
        points = rows("variational", figure=f, g_khz=g)
        spread.append(np.ptp(list(curves.values()), axis=0).max() / np.median(column(points, "error")))
        offset += [column(rows(t, figure=f, g_khz=g), "residual").mean() for t in curves if t != "published"]
    for text in ("The spins hardly move, and all calculations agree with each other within the error bars.", "All agree with each other within the error bars"):
        words(text, 0, max(spread), 1)
    for text in ("The measured values are lower by 0.10 to 0.16 on average", "the measured magnetization is lower by 0.10 to 0.16."):
        words(text, 0.095, min(offset), 0.105)
        words(text, 0.155, max(offset), 0.165)
    first = [rows("variational", figure=f, g_khz=g)[0]["value"] for f, g in (*WEAK, *STRONG)]
    words("also at the beginning, when all spins should be up.", 0.8, max(first), 0.95)
    words("At weak coupling it stays near one.", 0.8, min(column(rows("variational", figure=f, g_khz=g), "value").mean() for f, g in WEAK), 1)

    # the evolution of four ions
    shifted = {s: {k: in_time("exact_dynamics_n4_larger_basis.csv", k, trap_shift_khz=s) for k in ("sz_edge", "sz_mid")} for s in (0, -0.3, 0.3)}
    for f, inside in (("3d", 10), ("3e", 6)):
        points = rows("exact", figure=f, g_khz=6)
        t, z, p, e, low, high = (column(points, k) for k in ("t_us", "value", "prediction", "error", "low", "high"))
        at_once = np.abs(np.r_[z[t == 50], p[t == 50]]).max()
        for text in ("At strong coupling the spins of four ions lose their magnetization within 0.05 ms, as calculated (Fig. 3b, c).", "For four ions the fast decay at the start agrees with the exact evolution.",
                     "For four ions the fast decay agrees, and after 0.13 ms drifts of the trap prevent the test.", "For four ions at 6 kHz the fast decay agrees"):
            words(text, 0, at_once, 0.15)
        words("Up to 0.13 ms the exact evolution lies within the error bars at ten of 14 points for the first ion and at six of 14 for the second.", inside, int((np.abs(p - z) <= e)[t <= 130].sum()), inside)
        words("at ten of 14 points for the first ion and at six of 14 for the second", 14, int((t <= 130).sum()), 14)
        revival = (t >= 170) & (t <= 230)
        words("Later the measured values stay close to zero", 0, abs(z[revival].mean()), 0.101)
        words("whereas the exact evolution shows a revival around 0.2 ms.", 0.15, p[revival].mean(), 0.35)
        words("If this frequency is higher by 0.3 kHz, most of the revival disappears for both ions.", 0, shifted[0.3][SPINS[f, 4]](t[revival]).mean() / p[revival].mean(), 0.5)
        for text in ("From about 0.13 ms on, such a drift changes the calculation by more than an error bar at most points", "after 0.13 ms the drift changes the calculation by more than an error bar at most points.",
                     "After 0.13 ms the calculation depends too strongly on drifts of the trap to be tested.", "For four ions the fast decay agrees, and after 0.13 ms the data do not test the model."):
            words(text, 0.7, np.mean((high - low > e)[t > 130]), 1)
            words(text, 0, np.mean((high - low > e)[t < 130]), 0)

    # the evolution of 16 ions
    long = [r for r in read("td_ngsmps_n16.csv") if r["g_khz"] == 6]
    words("The entanglement of the spins comes close to the largest value that the state can represent", 0.9, column(long, "S_spin_bits").max() / np.log2(column(long, "max_bond_cap")[0]), 1)
    energy = column(long, "energy")
    number("the energy changes by {3}% although it should be constant", 100 * np.abs(energy / energy[0] - 1).max())
    sixteen = {f: rows("variational", figure=f, g_khz=6) for f in ("3h", "3i")}
    for text in ("Our approximate one comes close to the data, but its accuracy is unknown.", "The variational state comes close to the data, but it has not been shown to converge.", "For 16 ions the variational state comes close to the data, but its accuracy is unknown.",
                 "It comes close to the evolution of 16 ions, but its accuracy there is unknown."):
        words(text, 0, max(np.abs(column(points, "residual")).mean() for points in sixteen.values()), 0.1)
    number("The variational state has mean deviations of {0.057} and {0.082} from the two measured curves", *(np.abs(column(points, "residual")).mean() for points in sixteen.values()))
    for f, low, high in (("3h", 0.5, 1), ("3i", -0.1, 0.25)):
        for key in ("value", "prediction"):
            words("At strong coupling it follows the slow decay of the first ion (Fig. 3d) and the fast decay of the eighth ion (Fig. 3e).", low, np.median([r[key] for r in sixteen[f] if 50 <= r["t_us"] <= 150]), high)
    words("Later the measured magnetization of the eighth ion stays higher than the calculated one by about 0.08.", 0.07, -np.mean([r["residual"] for r in sixteen["3i"] if r["t_us"] >= 50]), 0.085)
    t = np.arange(0, 401, 2.0)
    wrong = {k: np.abs(in_time("td_ngsmps_n4.csv", k, g_khz=6)(t) - shifted[0][k](t)) for k in ("sz_edge", "sz_mid")}
    words("the variational state is accurate to 0.07 during the first 0.1 ms", 0.065, max(w[t <= 100].max() for w in wrong.values()), 0.075)
    words("but later the difference reaches 0.28.", 0.275, max(w.max() for w in wrong.values()), 0.285)
    fails = [select("hp_dynamics_n4_n16.csv", "t_us", k, n_sites=n, g_khz=6) for n in (4, 16) for k in ("sz_edge", "sz_mid")]
    fails = [t6[z6 < -1][0] for t6, z6 in fails]
    words("the approximation fails after 0.03 to 0.15 ms.", 30, min(fails), 30)
    words("the approximation fails after 0.03 to 0.15 ms.", 150, max(fails), 150)
    growth = {(r["n_sites"], r["g_khz"]): r["max_real_eig"] for r in read("hp_dynamics_n4_n16.csv")}
    for text in ("The harmonic approximation shows why the spins turn only at strong coupling", "Shows why the spins turn only at strong coupling.", "The harmonic approximation leaves the panels at strong coupling because it diverges."):
        words(text, 0, max(growth[n, 1] for n in (4, 16)), 1e-9)
        words(text, 10, min(growth[n, 6] for n in (4, 16)), 100)

    # the limits on the phonons
    published = {d: select("published_ground_states.csv", "g_khz", "C", figure=f, curve="nominal") for d, f in enumerate(TEN, 1)}
    limit = {(c, d): dmrg_ten_ions(d, c) for c in (9, 10, 11) for d in published}
    for text in ("With at most ten phonons our DMRG agrees with the published curves of all five pairs within 0.012.", "and with this limit our DMRG reproduces it."):
        words(text, 0, max(abs(at(limit[10, d], g) - c) for d in published for g, c in published[d].T), 0.012)
    line = read("two_ions_published.csv")
    for text in ("it agrees within 0.003 with our ground state for the stated parameters and at most ten phonons per ion.", "The same limit reproduces the published curve of two ions, apart from its displacement",
                 "The published curve of the ground state is drawn one step of its grid, 0.2 kHz, too far to the left.", "but it is drawn 0.2 kHz too far to the left.", "The curve for two ions is drawn 0.2 kHz too far to the left.",
                 "The published curve in **a** is drawn 0.2 kHz too far to the left"):
        words(text, 0, max(abs(r["C_next"] - r["C_published"]) for r in line), 0.003)
        words(text, 0.1999, min(np.diff([r["g_khz"] for r in line])), 0.2001)
    words("As drawn, it differs by up to 0.14.", 0.135, max(abs(r["C"] - r["C_published"]) for r in line), 0.145)
    axes = {(figure, n): rest for figure, n, *rest in coupling_axes()}
    text = "because their couplings follow a sine of the ramp and start from zero (see the next point)."
    words(text, 0, axes["2f", 2][1], 2e-4)
    words(text, -1e-3, axes["2f", 2][2], 1e-3)
    text = "In Fig. 2(f) of the paper the points of ten and 16 ions follow the ramp, and those of two and six ions the sine"
    for key, k in ((("2a", 10), 0), (("2f", 16), 0), (("2f", 2), 1), (("2f", 6), 1)):
        words(text, 0, axes[key][k], 2e-4)
        words(text, 0.02, axes[key][1 - k], 0.05)
    moved = list(central_pairs_on_the_sine())
    for f in (min, max):
        words("If the points of ten and 16 ions were converted to the sine like those of 14 ions, their couplings above $1.1\\thinspace g_c$ would be smaller by 2 to 4%", 0.02, 1 - f(factor for n, factor, _ in moved if n != 14), 0.0425)
    on_the_sine = [ratio for *_, ratio in moved] + central_pairs(sizes=(6,))
    words("and the lowest value of 35% would become 52%.", 0.515, min(on_the_sine), 0.525)
    words("The central ions would still be less correlated than calculated.", 0.5, max(on_the_sine), 0.9)
    text = "In one figure they follow the ramp of the paper, and in the other one a sine of it"
    for figure, k in (("2f", 0), ("S6d", 1)):  # k is 0 for the ramp of the paper and 1 for the sine of it
        words(text, 0, axes[figure, 14][k], 2e-4)
        words(text, 0.02, axes[figure, 14][1 - k], 0.03)
    for c in (9, 11):
        words("With nine or eleven the difference at 6 kHz is about 0.03.", 0.029, max(abs(at(limit[c, d], 6) - published[d][1][-1]) for d in published), 0.035)
    more = at(dmrg[1], 6) / published[1][1][-1]
    number("With a limit of 24 phonons the correlation of neighbours becomes larger, by {30}% at 6 kHz", 100 * (more - 1))
    number("at 6 kHz a limit of 24 gives a correlation of neighbours that is larger by {30}%.", 100 * (more - 1))
    words("and agrees with the variational state, which has no limit (Fig. 4a).", 0.995, at(variational[1], 6) / at(dmrg[1], 6), 1.005)
    chain = select("phonon_cutoff.csv", "cutoff", "correlation", chain="uniform", pair="center", max_bond=30, seed=1)
    best = next(r["C_center"] for r in lowest(read("qpt_uniform_scaling.csv")) if (r["n_sites"], r["g_over_gc"]) == (30, 1.6))
    words("In a chain of 30 ions at $1.6\\thinspace g_c$ even 20 phonons are not enough.", 0.05, 1 - chain[1][chain[0] == 20][0] / best, 0.1)
    score = {(theory, f): tables.score(rows(theory, figure=f), theory)[2] for theory in ("published", "dmrg") for f in TEN}
    for text in ("The published calculation is closer for the first three pairs", "Closer to the data for the three nearest pairs of ten ions, but only because it allows too few phonons.",
                 "For the nearest pairs in the chain of ten ions the published curve is closer to the data than ours (Table 1).", "For neighbours in the chain of ten ions the published calculation comes closer to the data, but only because it allows too few quanta of vibration.",
                 "For the three nearest pairs of ten ions the published calculation is closer to the data than DMRG with 24 phonons.", "The published calculation for ten ions is closer to the data for the nearest pairs, only because it allows too few phonons."):
        words(text, 0.005, min(score["dmrg", f] - score["published", f] for f in TEN[:3]), 0.05)
    words("The published calculation is closer for the first three pairs", 0.005, min(score["published", f] - score["dmrg", f] for f in TEN[3:]), 0.05)
    keys = ("sz_edge", "sz_mid", "n_loc_mid")
    figure3 = {k: in_time("published_dynamics.csv", k, figure="3d-g", g_khz=6)(t) for k in keys}
    local = {c: {k: in_time("exact_dynamics_n4_cutoff_s8.csv", k, mode_basis="local", g_khz=6, n_cut=c)(t) for k in keys} for c in (6, 8, 10)}
    distance = {c: np.array([np.abs(local[c][k] - figure3[k]).mean() for k in keys]) for c in local}
    for text in ("The published evolution of four ions at strong coupling agrees with our calculation if we allow at most eight phonons per ion.", "The limit of eight for four ions is the one among 6, 8 and 10 that fits the published curves."):
        words(text, 0, distance[8].max(), 0.02)
        words(text, 2, min((distance[c] / distance[8]).min() for c in (6, 10)), 100)
    exact = {"sz_mid": shifted[0]["sz_mid"](t), "n_loc_mid": in_time("exact_dynamics_n4_larger_basis.csv", "n_loc_mid", trap_shift_khz=0)(t)}
    departs = {k: t[np.abs(local[8][k] - exact[k]) > 0.05][0] for k in exact}
    words("first in the number of phonons and after about 0.15 ms also in the spin of the second ion (Fig. 4b, c).", 0.14, departs["sz_mid"] / 1e3, 0.16)
    words("first in the number of phonons", 30, departs["sz_mid"] - departs["n_loc_mid"], 100)

    # methods, checks and limits
    slow, sudden = ({n: ((blue + red) / 2, (blue - red) / 2 - 1e3 * (max(modes) - min(modes)), (blue - red) / 2) for n, (_, modes, blue, red) in chain.items()} for chain in chains())
    spin = [s for s, _, _ in slow.values()]
    number("For the ground states $\\omega_0$ lies between {28} and {53} kHz", min(spin), max(spin))
    number("After the sudden start $\\omega_0={2}$ kHz", *{s for s, _, _ in sudden.values()})
    for n, edge in ((2, 29), (4, 29), (16, 63)):
        words("the vibrations lie between −29 and 29 kHz for two and four ions and between −63 and 63 kHz for 16 ions.", edge - 0.5, min(-sudden[n][1], sudden[n][2]), edge + 0.5)
        words("the vibrations lie between −29 and 29 kHz for two and four ions and between −63 and 63 kHz for 16 ions.", edge - 0.5, max(-sudden[n][1], sudden[n][2]), edge + 0.5)
    found = {r["n_sites"]: 4 * r["gc_mf_khz"] ** 2 / slow[int(r["n_sites"])][0] for r in read("qpt_exp_sizes_bands.csv")}
    number("With these values the lowest vibration lies at {2.07} to {2.17} kHz", min(found.values()), max(found.values()))
    number("and the measured spectra give {1.95} to {2.06} kHz.", *(f(lowest for _, lowest, _ in slow.values()) for f in (min, max)))
    older = next(r for r in read("qpt_exp_n10_pairs.csv") if (r["trap_shift_khz"], r["g_khz"]) == (0, 6))
    number("have {2.13} kHz for ten ions", 4 * older["gc_mf_khz"] ** 2 / slow[10][0])
    words("have 2.13 kHz for ten ions", 0.999, select("phonon_cutoff.csv", "cutoff", "correlation", chain="calibrated", pair=1, max_bond=30, seed=1)[1][-1] / older["C_d1"], 1.001)
    words("so the same coupling in kHz is a smaller multiple of g_c there", 0.95, critical[1] / older["gc_mf_khz"], 0.99)
    basis = {(r["cutoffs"], r["cutoff_tail"] < 0.01) for r in read("exact_dynamics_n4_larger_basis.csv")}
    text = "For four ions at 6 kHz we use the four collective vibrations with at most 5, 33, 8 and 5 quanta."
    claims.report(text in claims.text and basis == {("6x34x9x6", True)}, text, "levels " + ", ".join(b for b, _ in basis))
    words("and the bond dimension is 30.", 30, np.median(column(read("dmrg_ten_ions.csv"), "max_bond")), 30)
    for n, g, bond in ((2, 7, 8), (4, 6, 16), (16, 6, 24)):
        words("with bond dimension 8 for two, 16 for four and 24 for 16 ions at strong coupling.", bond, max(r["max_bond_cap"] for r in read(f"td_ngsmps_n{n}.csv") if r["g_khz"] == g), bond)
    bars = []
    for f, g in (*WEAK, *STRONG):
        points = rows("variational", figure=f, g_khz=g)
        bars.append(min(np.abs(column(points, "error") - np.sqrt((1 - column(points, "value") ** 2) / m)).max() for m in (200, 400)))
    words("The error bars of Fig. 3 are those expected from 200 or 400 repetitions, without systematic errors.", 0, max(bars), 2e-4)
    smaller = max(np.abs(in_time("exact_dynamics_n4.csv", k, g_khz=6)(t) - shifted[0][k](t)).max() for k in shifted[0])
    number("the magnetization changes by up to {0.032}", smaller)
    words("less than half of the error bar.", 0, smaller / min(np.median(column(rows("exact", figure=f, g_khz=6), "error")) for f in ("3d", "3e")), 0.5)
    fourteen = rows("variational", figure="2f", n_ions=14)
    for value in (len(fourteen), sum(r["finding"] == "inconclusive" for r in fourteen)):
        words("All nine points are therefore inconclusive.", 9, value, 9)
    axis = [np.array([r["g_over_gc"] for r in read("measured.csv") if r["figure"] == f and r["n_ions"] == 14]) for f in ("S6d", "2f")]
    words("For 14 ions the paper plots the same points at couplings that differ by up to 2% between two figures.", 0.015, np.abs(axis[0] / axis[1] - 1).max(), 0.0205)
    words("The numbers for 16 ions are inconclusive, because the numerical error is unknown.", 82, sum(r["reason"] == "convergence unknown" for points in sixteen.values() for r in points), 82)
    print("Not recomputed here: statements of the paper, the separate calculation for two ions (two_ions.py), the reading error of the figures (code/src/read_figures.py),")
    print("and the numbers of supplementary/ (checks.py).")
    return claims.finish()


if __name__ == "__main__":
    sys.exit(main())
