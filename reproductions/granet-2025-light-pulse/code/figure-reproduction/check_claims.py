"""Recompute the numbers of the report from the tables in data/ and compare them with the printed ones.

usage: check_claims.py

Every line below quotes the report, README.md or AGENTS.md. The check fails if the text has changed, if a calculated value does
not round to the number in braces, or if a statement in words leaves the limits that are printed with it.
"""
import sys

import numpy as np

import table01_values
import table02_errors
from checks import CIRCUITS, LATER, MEASURED, STEPS, after, damping, difference, distance, published, rise, share, value
from common import Claims, read
from compare import PULSE, TASKS, TIMES, comparison, noise, predict
from fig02_light import correlations, measured as measured_pairs


def agreement():
    """Number of predictions of the exact circuit within the error bar, and their total, for mitigated and raw values."""
    counts = {}
    for task in TASKS:
        for _, theory, name, *_, finding, _ in comparison(task, MEASURED, CIRCUITS):
            if theory == "light":
                counts.setdefault("mitigated" in name, []).append(finding == "within")
    return {mitigated: (sum(found), len(found)) for mitigated, found in counts.items()}


def main():
    claims = Claims()
    number, words = claims.number, claims.words
    for module, table in ((table01_values, "Table 1"), (table02_errors, "Table 2")):
        for line in module.lines():
            claims.row(line, table)
    for extreme in (min, max):
        words("Every circuit is repeated 225 to 400 times.", 225, extreme(r["shots"] for r in read("measured.csv") if r["shots"] == r["shots"]), 400)
    tau = next(r["value"] for r in read("angles.csv") if r["name"] == "tau")
    number(r"The pulse lasts half a period of the light, until $s=\pi/\omega={0.75}/t$.", PULSE)
    number(r"Every time step of length $\tau={0.375}/t$", tau)
    words("the repulsion turns the phase of a doublon by three radians", 3, 8 * tau, 3)

    # the exact circuit and the data
    (inside, total), (raw_inside, raw_total) = agreement()[True], agreement()[False]
    for text in ("The mitigated values agree with the exact circuit at seven of the eight points in Fig. 1a and b.",
                 "This holds for seven of the eight mitigated values and for one of the 18 raw values in Figs. 1 and 2b.",
                 "Agrees with seven of the eight values that the authors corrected for noise.",
                 "The exact circuit agrees with seven of the eight mitigated values."):
        words(text, 7, inside, total - 1)
    words("and for one of the 18 raw values", 1, raw_inside, raw_total - 17)
    words("The raw values of the staggered sum lie below the exact circuit at all four times", -10, max(distance(s, "staggered", "light-2") for s in TIMES), 0)
    words("the circuit without light differs from the mitigated values by no more than about two of their large error bars", 0,
          max(abs(distance(s, "staggered_mitigated", "dark-2")) for s in TIMES), 2.1)
    words("its mitigated value coincides with the exact circuit", 0, abs(distance("pulse", "doublons_mitigated", "light-2")), 0.5)
    words("and lies far above the circuit without light", 10, distance("pulse", "doublons_mitigated", "dark-2"), 100)

    # the increase without light
    for text in ("more than half of the increase also occurs without light", "In the calculation more than half of it also occurs without light.",
                 "In the calculation, more than half of the increase does not need the light", "More than half of the increase remains.",
                 "In the calculation more than half of the increase also occurs without light."):
        words(text, 0.5, share(2, PULSE), 0.65)
    number("In the calculation, {57}% of the increase of the staggered sum also occurs without light.", 100 * share(2, PULSE))
    words("the staggered sum rises to two thirds of its value with light", 0.62, value("dark-2", PULSE, "staggered") / value("light-2", PULSE, "staggered"), 0.7)
    for text in ("becomes even larger without light than with it", "The part from nearest neighbours does not need the light."):
        words(text, 1.1, value("dark-2", PULSE, "distance1") / value("light-2", PULSE, "distance1"), 2)
    remains = rise("dark-24") / rise("dark-2")
    for text in ("With short steps most of the increase without light disappears", "A small part remains without light, because the prepared state is not exactly the ground state"):
        words(text, 0.05, remains, 0.3)
    for text in ("Directly after the pulse, the signal is this large mostly because the two time steps of the pulse are long.", "Directly after the pulse, the signal is this large mainly because the time steps are long.",
                 "Directly after the pulse, the signal is this large mostly because the two time steps are long.", "and the increase with light shrinks as well"):
        words(text, 0.05, rise("light-24") / rise("light-2"), 0.3)
    words("Directly after the pulse, this part is still more than half of the increase with light.", 0.5, share(24, PULSE), 0.6)
    raw, error = difference(MEASURED["pulse", "staggered"], MEASURED["before", "staggered"])
    words("The increase is clear in the raw data.", 5, raw / error, 20)

    # observations that need the light
    pairs, bonds = measured_pairs()
    diagonal, nearest = [(1, 1), (1, -1)], [(1, 0), (0, 1)]
    words("Directly after the pulse, the raw density lies above it, as the paper notes", 3, (MEASURED["pulse", "doublons"][0] - 0.25) / MEASURED["pulse", "doublons"][1], 100)
    words("whereas without light it stays far below", 0, max(value("dark-2", t, "doublons") for t in TIMES.values()), 0.18)
    words("the pair correlation between diagonal neighbours is negative", -100, max(pairs[r][0] / pairs[r][1] for r in diagonal), -3)
    words("Without light it is weak at this time.", 0, max(abs(correlations()["dark-2", r][0]) for r in diagonal), 0.01)
    strength, error = -sum(pairs[r][0] for r in diagonal), np.hypot(*(pairs[r][1] for r in diagonal))
    words("Random errors weaken correlations, so they cannot explain the measured strength.", 4, (strength + sum(correlations()["dark-2", r][0] for r in diagonal)) / error, 100)
    along, across = (bonds[n][0] / bonds[n][1] for n in ("bond_x", "bond_y"))
    words("the correlation between nearest neighbours is large along the field", 10, along, 100)
    words("and vanishes across it", 0, abs(across), 2)
    dark = [value("dark-2", PULSE, n) for n in ("bond_x", "bond_y")]
    words("and without light they are equivalent in the calculation", 0.95, dark[0] / dark[1], 1.05)
    x, error = difference(pairs[1, 0], pairs[0, 1])
    words("When the field points along the diagonal, the device shows no difference between the two directions", 0, abs(x) / error, 1)
    for text in ("without a field the calculated correlation grows in both directions", "Without light the correlation would increase in both directions."):
        words(text, 2, min(dark) / value("dark-2", 0, "bond_x"), 10)
    field = [value("horizontal-2", PULSE, n) for n in ("bond_x", "bond_y")]
    words("The field strengthens it along its own direction", 1.5, field[0] / dark[0], 10)
    words("and suppresses it across.", 0, field[1] / dark[1], 0.1)
    words("the part from nearest neighbours is zero within the error on the device", 0, abs(MEASURED["relax1", "distance1"][0]) / MEASURED["relax1", "distance1"][1], 1)
    words("and small in the exact circuit", 0, value("light-2", TIMES["relax1"], "distance1") / value("light-2", PULSE, "distance1"), 0.2)
    words("while the part from distance two remains", 3, MEASURED["relax1", "distance2"][0] / MEASURED["relax1", "distance2"][1], 100)
    words("Without light, nearest neighbours dominate at all times.", 0.6, min(value("dark-2", t, "distance1") / value("dark-2", t, "staggered") for t in (*TIMES.values(), PULSE / 2)), 1)
    for stage in LATER[1:]:  # chi-square with one degree of freedom, 6.6 at a significance of 1%
        words("Noise that weakens all parts by a similar factor cannot turn the second pattern into the first.", 6.6, damping(stage, "dark-2"), 100)

    # signs
    for text in ("The signs of the correlations are the reverse of those in η pairing", "The measured and the calculated signs are the reverse"):
        words(text, 3, min([pairs[r][0] / pairs[r][1] for r in nearest] + [-pairs[r][0] / pairs[r][1] for r in diagonal]), 100)
        words(text, 0.03, min([correlations()["light-2", r][0] for r in nearest] + [-correlations()["light-2", r][0] for r in diagonal]), 1)
    words("The positive sign between nearest neighbours already exists in the insulator before the pulse.", 5,
          min(MEASURED["before", n][0] / MEASURED["before", n][1] for n in ("bond_x", "bond_y")), 100)
    keys = {(c, t) for c, t, _ in CIRCUITS}
    worst = max(abs(value(c, t, "staggered") - 2 * (value(c, t, "doublons") - value(c, t, "eta"))) for c, t in keys)
    words("It equals $2(d-e)$", 0, worst, 1e-12)
    positive = [MEASURED[s, "staggered"][0] / MEASURED[s, "staggered"][1] for s in LATER]
    words("It is positive on the device and in all calculations after the pulse", 2, min(positive), 100)
    words("It is positive on the device and in all calculations after the pulse", 0.1, min(min(after(c, "staggered")) for c in ("light-2", "dark-2", "light-12")), 1)
    grows = {n: rise("light-2", n) for n in ("eta", "doublons")}
    words("The pulse does increase $e$ in the calculation", 0.05, grows["eta"], 1)
    for text in ("But it increases $d$ by more", "The strength of η pairing increases, but less than the doublon density."):
        words(text, 2, grows["doublons"] / grows["eta"], 10)

    # length of the time steps
    end = {(light, m, n): value(f"{light}-{m}", PULSE, n) for light in ("light", "dark") for m in STEPS for n in ("staggered", "doublons", "distance2", "eta")}
    words("From two to 24 steps the staggered sum falls to about a third.", 0.3, end["light", 24, "staggered"] / end["light", 2, "staggered"], 0.37)
    words("Directly after the pulse, the correlation summed over all distances is about a third of the value in two steps.", 0.3, end["light", 12, "staggered"] / end["light", 2, "staggered"], 0.37)
    number("Two long time steps give a staggered sum of {0.384} directly after the pulse, and 24 short steps {0.136}.", *(end["light", m, "staggered"] for m in (2, 24)))
    words("With three steps it is even smaller with light than without.", 0, end["light", 3, "staggered"] / end["dark", 3, "staggered"], 0.9)
    for text, names in (("The doublon density, the part from distance two and the strength of η pairing are larger with light than without for every number of steps.", ("doublons", "distance2", "eta")),
                        ("In the calculation the light raises the strength of η pairing for every number of steps.", ("eta",))):
        words(text, 1.5, min(end["light", m, n] / end["dark", m, n] for m in STEPS for n in names), 100)
    for text, m in (("With 24 steps the staggered sum keeps about four fifths of its value or more", 24), ("Later it is about four fifths or more.", 12)):
        words(text, 0.78, min(value(f"light-{m}", TIMES[s], "staggered") / value("light-2", TIMES[s], "staggered") for s in LATER[1:]), 0.82)
    for text in ("and most of its increase then needs the light", "with short steps most of the increase needs the light"):
        words(text, 0, max(share(24, TIMES[s]) for s in LATER[1:]), 0.3)
    turns = np.diff(np.sign(np.diff(after("light-12", "doublons"))))
    words("whereas in 12 steps the averages oscillate", 2, np.count_nonzero(turns), 10)

    # errors
    rows = list(table02_errors.errors())
    words("The mitigation more than triples the statistical errors.", 3, min(mitigated / error for _, error, mitigated, *_ in rows if mitigated), 4)
    words("The estimated effect of the lattice size is much smaller than the statistical errors.", 0, max(max(shapes, abs(larger)) / error for _, error, _, shapes, larger, *_ in rows), 0.2)
    words("for the part from distance two it almost reaches the error bar of the raw values", 0.8,
          max(predict(CIRCUITS, "light-2", TIMES[s], "distance2")[1] / MEASURED[s, "distance2"][1] for s in LATER), 1)
    words("The raw values deviate from the exact circuit by up to about five standard errors.", 4.5, max(abs(raw) / error for _, error, *_, raw in rows), 5.5)
    fraction, _, estimate, _, raw, error = next(numbers for stage, *numbers in noise(MEASURED, CIRCUITS) if stage == "pulse")
    words("After the pulse the staggered sum would then come out right", 0, abs(estimate - raw) / error, 0.5)
    raw, error = MEASURED["pulse", "distance1"]
    words("but the part from nearest neighbours too small.", 3, (raw - (1 - fraction) * value("light-2", PULSE, "distance1")) / error, 10)
    words("Directly after the pulse, the two long steps cause the largest error.", 1, min(steps / max(error, mitigated or 0, shapes, abs(larger), abs(raw)) for _, error, mitigated, shapes, larger, steps, raw in rows), 10)

    offset, steps = ([abs(f(s)) for s in LATER[1:]] for f in (lambda s: MEASURED[s, "staggered"][0] - value("light-2", TIMES[s], "staggered"),
                                                            lambda s: value("light-24", TIMES[s], "staggered") - value("light-2", TIMES[s], "staggered")))
    words("At the two later times the effect of the noise on the staggered sum is larger.", 2, min(np.divide(offset, steps)), 10)

    # Table 3
    words("On the device they are equally strong along one diagonal.", 0.85, -pairs[1, -1][0] / np.mean([pairs[r][0] for r in nearest]), 1.15)
    start = value("light-2", 0, "staggered")
    words("True in the calculation, with and without light.", 2, min(value(c, TIMES[s], "staggered") for c in ("light-2", "dark-2") for s in LATER) / start, 10)
    excess = [difference(MEASURED[s, "staggered"], MEASURED["before", "staggered"]) for s in LATER[1:]]
    both = np.mean([MEASURED[s, "staggered"][0] for s in LATER[1:]]) - MEASURED["before", "staggered"][0]
    error = np.hypot(np.hypot(*(MEASURED[s, "staggered"][1] for s in LATER[1:])) / 2, MEASURED["before", "staggered"][1])
    number("In the raw data the excess is {1.7} and {1.9} standard errors at the two times, and {2.5} for both together.", *(x / e for x, e in excess), both / error)
    loss, error = difference(MEASURED["pulse", "distance1"], MEASURED["relax1", "distance1"])
    words("The decrease is clear on the device.", 5, loss / error, 20)
    for circuit, low, high in (("light-2", 0.1, 1), ("dark-2", -1, 0.025)):
        for stage in LATER[1:]:
            words("In the calculation a decrease of this size needs the light", low, value(circuit, PULSE, "distance1") - value(circuit, TIMES[stage], "distance1"), high)
    words("and in 12 steps this part oscillates instead (Fig. 1c)", 2, np.count_nonzero(np.diff(np.sign(np.diff(after("light-12", "distance1"))))), 10)
    text = "It is {}, {} and {} at the three times.".format(*(table01_values.short(*MEASURED[s, "larger"]) for s in LATER))
    claims.report(text in claims.text, text, "values with errors")
    for stage in LATER[1:]:
        x, error = difference(MEASURED[stage, "larger"], MEASURED["pulse", "larger"])
        words("On the device it does not change within its error.", 0, abs(x) / error, 0.5)
        for circuit in ("light-2", "dark-2"):
            growth = sum(value(circuit, TIMES[stage], n) - value(circuit, PULSE, n) for n in ("distance2", "beyond"))
            words("The part from all larger distances grows a little in the exact circuit and in the circuit without light.", 0, growth, 0.05)

    # checks
    deviations = {figure: abs(theirs - ours) for figure, _, _, theirs, ours in published()}
    words("our calculation gives the same numbers to seven decimal places", 0, max(deviations.pop(f) for f in ("S22(a)", "S24(a)", "S24(e)")), 5e-8)
    words("Our averages over all sites differ from them by at most 0.0004.", 0, max(deviations.values()), 4e-4)
    number("and we obtain {0.0174} on 16 sites", value("light-2", 0, "bond_x"))
    quspin = [r["max_difference"] for r in read("quspin_check.csv")]
    words(r"agree with the library QuSpin to $3\times10^{-15}$ for 128 sets of correlations", 0, max(quspin), 3e-15)
    words("for 128 sets of correlations", 128, len(quspin), 128)
    words("for 36 sites agrees with our staggered sum after the pulse", -1, (value("light-2", PULSE, "staggered") - 0.38364) / 0.005, 1)
    print("Not recomputed here: the number of exact values in the paper, the comparisons with the programs of the audits, and with the released programs and shots (code/src/extract.py).")
    return claims.finish()


if __name__ == "__main__":
    sys.exit(main())
