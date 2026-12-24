"""Recompute the numbers of the report from the tables in data/ and compare them with the printed ones.

usage: check_claims.py

Every line below quotes the report, README.md or AGENTS.md. The check fails if the text has changed, if a calculated value does
not round to the number in braces, or if a statement in words leaves the limits that are printed with it.
"""
import sys

import numpy as np

import checks
import table01_deviations as table1
import table02_adjusted as table2
from common import Claims, read
from compare import (FIRST, GROUPS, HALVES, MEASUREMENTS, PRINTED, SECOND, TIMES, angle, chi_square, deviation, fitted, in_error_bars, inside, measured, select,
                     traces)

CHI2 = {"x": (6.9, 3.7, 2.9), "y": (6.7, 2.5, 2.0)}
"""Values printed in the paper for one, two and three groups, in thousands."""


def main():
    claims = Claims()
    number, words = claims.number, claims.words
    calculated, experiment = traces(), measured()
    unequal = {k: t for k, t in calculated.items() if k[0] != "equal"}
    with_spin = {k: t for k, t in unequal.items() if k[1] != "published"}
    individual = sorted({i for m, i, _ in unequal if m == "individual"})
    for table, name in ((table1, "Table 1"), (table2, "Table 2")):
        for line in table.lines():
            claims.row(line, name)

    def average(model, inputs):
        """Mean deviation of the mean spin in error bars, over both initial states."""
        return np.mean([in_error_bars(calculated[model, inputs, a], a) for a in "xy"])

    g, means, _, reading = checks.couplings()
    words("the couplings differ by a factor of seven", 6.5, g.max() / g.min(), 7.5)
    for extreme in (min, max):
        for text in ("Deviations of about five error bars remain on average", "the mean spin deviates by about five error bars on average from individual couplings"):
            words(text, 4.4, extreme(average("individual", i) for i in individual), 5.5)
        words("Deviates by about five error bars on average", 4.4, extreme(in_error_bars(calculated["individual", i, a], a) for i in individual for a in "xy"), 5.5)
        words("The mean spin deviates by five to seven error bars on average", 4.5,
              extreme(in_error_bars(calculated[m, "printed", a], a) for m in ("two", "three") for a in "xy"), 7.0)

    early = [np.ptp([t[:3, :3] for (_, _, start), t in calculated.items() if start == a], axis=0).max() for a in "xy"]
    number("During the first half millisecond all models agree within {0.03}", max(early))
    returned = [1 - z[-1] / z.min() for z in (experiment[a][:, 2] for a in "xy")]
    words("then return most of the way", 0.75, min(returned), 1)
    tilt = [t[-1, 2] for (m, _, _), t in calculated.items() if m == "equal"]
    words("In this model they are still strongly tilted at the end.", -1, max(tilt), -0.7)
    words("With equal couplings the spins stay tilted towards $-z$ until 4 ms", -1, max(tilt), -0.7)
    for a in "xy":
        number("it falls to about {0.6} of its largest value", experiment[a][-1, 3])

    ratio = {a: deviation(calculated["two", "printed", a], a)[2] / deviation(calculated["equal", "printed", a], a)[2] for a in "xy"}
    for text in ("the mean deviation of its $z$ component falls to a quarter for one initial state and to a fifth for the other.",
                 "the mean deviation of the $z$ component falls to a quarter (start along $-x$) and to a fifth (start along $-y$)"):
        words(text, 0.23, ratio["x"], 0.27)
        words(text, 0.18, ratio["y"], 0.22)
    rows, angles = read("explicit.csv"), {a: curve[-1] for a, (curve, _) in checks.halves("printed").items()}
    for a in "xy":
        strong, weak, mean = select(rows, ("z_1", "z_2", "z"), inputs="printed", groups=2, initial=a).T
        back = (TIMES >= 1) & (TIMES <= 2.75)
        words("and they return by similar amounts until about 2.75 ms.", 0.7, np.ptp(strong[back]) / np.ptp(weak[back]), 1.3)
        words("Then the weakly coupled half continues and passes zero between 3 and 3.5 ms", 3, checks.crossing(weak), 3.5)
        for text in ("while the strongly coupled half remains partly tilted.", "because the weakly coupled half passes this plane while the other half remains partly tilted."):
            words(text, -1, strong[TIMES > 1].max(), -0.3)
        words("At 4 ms the mean of both is close to zero although neither half is there.", 0, abs(mean[-1]), 0.1)
        words("At 4 ms the mean of both is close to zero although neither half is there.", 0.3, min(abs(strong[-1]), abs(weak[-1])), 1)
    number("enclose an angle of {65} degrees if the ions start along $-x$ and of {136} degrees if they start along $-y$", angles["x"], angles["y"])
    exact = {a: calculated["two", "exact", a][:, 3] for a in "xy"}
    words("The total spin falls because these two large spins no longer point in the same direction.", 0,
          max(abs(total - exact[a]).max() for a, (_, total) in checks.halves("printed").items()), 0.05)
    for text, inputs in (("the deviations of the other two components even grow", "printed"), ("The same is true for the curves published", "published")):
        words(text, 0.02, min((deviation(calculated["two", inputs, "x"], "x") - deviation(calculated["equal", inputs, "x"], "x"))[:2]), 1)

    words("the mean spin deviates from the experiment by six error bars with two groups", 5.5, average("two", "printed"), 6.5)
    words("and by five with a separate coupling for every ion", 4.5, average("individual", "printed"), 5.5)
    pairs = [("printed", "printed"), ("zero", "printed"), ("curves", "curves")]
    closer = [deviation(calculated["individual", i, a], a)[3] - deviation(calculated["two", j, a], a)[3] for i, j in pairs for a in "xy"]
    words("The total spin does not come closer.", -0.002, min(closer), 1)
    crossings = checks.crossings(calculated)
    signs = [np.sign(measured()[a][(TIMES >= 1) & (TIMES <= 2), k]) for a in "xy" for k in range(3)]
    words("Three of the six measured curves in Fig. 2 pass zero between 1 and 2 ms", 3, sum(len(set(s)) > 1 for s in signs), 3)
    delay = {a: [t - first for (start, _), (first, _, models) in crossings.items() if start == a for (m, _), t in models.items() if m != "equal"] for a in "xy"}
    number("The calculated curves do so {0.2} to {0.4} ms later for spins that start along $-x$ and {0.4} to {0.7} ms later for those that start along $-y$.",
           min(delay["x"]), max(delay["x"]), min(delay["y"]), max(delay["y"]))
    number("three components pass zero {0.2} to {0.7} ms later than in the experiment", min(delay["x"]), max(delay["y"]))
    late = [(experiment["y"] - t)[TIMES > 3, 3].min() for (_, _, a), t in with_spin.items() if a == "y"]
    words("the calculated total spin becomes much too small after 3 ms", 0.1, min(late), 1)
    end = {k: t[-1, 3] / experiment[k[2]][-1, 3] for k, t in with_spin.items()}
    for text in ("It ends at about half of the measured value.", "the total spin ends at about half of the measured value"):
        for extreme in (min, max):
            words(text, 0.4, extreme(r for (_, _, a), r in end.items() if a == "y"), 0.6)
    above = np.array([(calculated["two", inputs, "x"] - experiment["x"])[TIMES >= 3, 3] for inputs in ("printed", "exact")])
    number("two groups lie {0.1} to {0.2} above the measured total spin between 3 and 3.75 ms", above[:, :-1].min(), above[:, :-1].max())
    words("and come close to it only at the last time.", 0, above[:, -1].max(), 0.08)
    words("Three groups and individual couplings end clearly below the experiment.", 0, max(r for (m, _, a), r in end.items() if a == "x" and m != "two"), 0.8)
    words("The total spin ends too low.", 0, max(r for (m, _, _), r in end.items() if m == "individual"), 0.65)

    vibration, sites = checks.oscillator(calculated), checks.sites(calculated)
    groups = np.array([v[:2] for (m, _), v in vibration.items() if m != "equal"]).max(axis=0)
    for text in ("with unequal couplings no value changes by more than 0.04", "differs from the approximate one by at most 0.04 if the couplings are unequal"):
        words(text, 0, groups.max(), 0.04)
    words("The calculation with one site for every ion passes the same test.", 0, max(max(v) for v in sites.values()), 0.04)
    last = calculated["two", "exact", "y"][-1, 3], experiment["y"][-1, 3]
    number("it gives a total spin of {0.280} at 4 ms, and the experiment {0.596}", *last)
    half_digit = {a: spin for (name, a), (spin, _) in checks.rounding().items() if name == "detuning_khz"}
    number("the mean spin calculated for two groups changes by up to {0.4} at single times", max(half_digit[a] for a in FIRST))
    second_measurement(claims, half_digit)
    adjusted_inputs(claims)

    distance = checks.published_curves(calculated)
    number("With the printed inputs our curves differ from them by up to {0.26} at single times",
           max(largest for (_, inputs, _), (_, largest) in distance.items() if inputs == "printed"))
    for text in ("It reproduces all published curves within about {0.01} after three changes.", "The published curves follow, within about {0.01}"):
        number(text, max(largest for (_, inputs, _), (_, largest) in distance.items() if inputs == "curves"))
    published_inputs(claims)
    for m in ("two", "three"):
        words("With the Hamiltonian as printed, the phases need the opposite sign.", 0.1, max(distance[m, "field", a][1] for a in "xy"), 1)
    text = "The two deviations of the first measurement described above remain with either sign."
    words(text, 0.15, min(models[m, "phases"] - first for first, _, models in crossings.values() for m in ("two", "three")), 0.8)
    words(text, 0.1, min((experiment["y"] - calculated[m, "phases", "y"])[TIMES > 3, 3].min() for m in ("two", "three")), 1)
    falls = [1 - chi_square(calculated[m, "phases", a], a) / chi_square(calculated[m, "exact", a], a) for m in ("two", "three") for a in "xy"]
    for extreme in (min, max):
        words("$\\chi^2$ falls by about a fifth for both initial states and for two and three groups", 0.15, extreme(falls), 0.25)
    published = [chi_square(calculated[m, "published", a], a) / chi_square(calculated[m, "printed", a], a) for m in GROUPS for a in "xy"]
    for extreme in (min, max):
        words("The deviations have a similar size.", 0.8, extreme(published), 1.2)

    number("| Couplings of the single ions | {0.05} to {0.35} kHz |", g.min(), g.max())
    number("A reading changes by {0.004} kHz in the median, and by at most {0.018} kHz", np.median(reading), reading.max())
    words("The means of the groups agree with the printed ones within 0.01 kHz.", 0,
          max(abs(np.array(means[m]) - PRINTED[m]).max() for m in PRINTED), 0.01)

    paper = [chi_square(calculated[m, "published", a], a) / 1000 - CHI2[a][k] for k, m in enumerate(GROUPS) for a in "xy"]
    words("give the six values of $\\chi^2$ that the paper prints", 0, max(map(abs, paper)), 0.05)
    number("The approximation changes the mean spin by at most {0.03} and the total spin by at most {0.04} for two and three groups. "
           "For equal couplings it changes the mean spin by up to {0.09}.", *groups, max(v[0] for (m, _), v in vibration.items() if m == "equal"))
    shift = [abs(chi_square(calculated[m, "printed", a], a) / chi_square(calculated[m, "exact", a], a) - 1) for m in GROUPS for a in "xy"]
    number("The largest change of a $\\chi^2$ is {2}%.", 100 * max(shift))
    words("an independent program with sparse matrices gives the same values to five digits", 0, checks.endpoint(calculated), 5e-6)
    words("this method agrees with the exact calculation within 0.04 at all times", 0, max(max(v) for v in sites.values()), 0.04)
    halved = [max(r[k] for k in ("max_dx", "max_dy", "max_dz", "max_ds2")) for r in read("checks.csv")
              if r["field_khz"] == 0.09 and (r["clusters"], r["steps"]) in ((1, 384), (2, 48))]
    words("the approximate calculations for one and two groups change by less than 0.001", 0, max(halved), 0.001)
    spin = checks.individual_settings()
    number("doubling the bond dimension changes the total spin at 4 ms by {0.006}", spin["bond dimension 8"] - spin["traces"])
    words("and a smaller time step changes it by less than 0.001", 0, abs(spin["half the time step"] - spin["traces"]), 0.001)
    second_crystal(claims)

    print("Not recomputed here: the error bars in the plot of the total spin (read from the paper), the time step of the exact calculation, which "
          "`code/src/explicit_oscillator.py --steps 2` tests, and the random trajectories for equal couplings, which `code/src/truncated_wigner.py check` tests.")
    return claims.finish()


def second_crystal(claims):
    """Sentences about the 200 ions, for both signs of the phases."""
    traces200 = checks.crystal()
    apart = {key: abs(trace - experiment).mean(axis=0) for key, (experiment, trace) in traces200.items()}
    ratios = []
    for name in ("phases as drawn", "opposite phases"):
        claims.words("the calculation from $-y$ follows the measured $y$ and $z$ components", 0, max(apart[name, "y"][1:3]), 0.1)
        claims.words("the released single shots speak for $-y$", 0, max(apart[name, "y"] / apart[name, "plus_y"]), 0.7)
        for start, small in (("x", (1, 2)), ("y", (0,))):
            experiment, trace = traces200[name, start]
            ratios += [abs(trace[:, k]).max() / abs(experiment[:, k]).max() for k in small]
    claims.words("components that stay small in the experiment become up to three times as large", 2.5, max(ratios), 3.5)


def second_measurement(claims, half_digit):
    """Sentences about the spins that start along +x and +y, with the printed inputs."""
    number, words = claims.number, claims.words
    calculated, experiment = traces(SECOND), measured(SECOND)
    models = [parts for _, count, *parts in table2.values() if count == 0]  # for both measurements: mean spin in error bars, total spin
    for k in range(2):
        words("the mean spin deviates in the same order of the four models as before", 0, -max(np.diff([parts[k][0] for parts in models])), 10)
    words("but by more (Table 2).", 1.2, min(second[0] / first[0] for first, second in models), 2)
    second_total, first_total = (np.mean([t[:, 3].mean() for t in measured(starts).values()]) for starts in (SECOND, FIRST))
    words("The total spin falls less than in the first measurement", 0.05, second_total - first_total, 1)
    words("so equal couplings are now the closest model for it.", 0.02, min(second[1] for _, second in models[1:]) - models[0][1][1], 1)
    for extreme in (min, max):
        remaining = extreme(np.mean([in_error_bars(calculated["individual", inputs, a], a) for a in SECOND]) for inputs in ("printed", "zero", "curves"))
        for text in ("and of about eight in a second measurement with 60 ions.", "With individual couplings about eight error bars remain", "and by about eight in the second measurement.",
                     "In the second measurement the deviations are larger, about eight error bars for individual couplings with the printed inputs."):
            words(text, 7.5, remaining, 8.5)
        words("and by eight to ten in a second measurement.", 7.5, extreme(in_error_bars(calculated[m, "exact", a], a) for m in ("two", "three") for a in SECOND), 10)
    lowest = min((experiment["plus_x"] - calculated["individual", inputs, "plus_x"])[TIMES >= 1, 3].min() for inputs in ("printed", "zero", "curves"))
    words("for spins that start along $+x$ the calculated total spin falls much too fast", 0.08, lowest, 1)

    faster = checks.turn(SECOND) / checks.turn(FIRST) - 1
    for text in ("In the second measurement they turn faster by about a tenth", "The field was stronger than printed, by about a tenth."):
        words(text, 0.08, faster, 0.14)
    angles = [checks.first_turn(t) for (_, inputs, a), t in (traces(FIRST) | calculated).items() if inputs in ("exact", "printed", "zero") and a in ("y", "plus_y")]
    words("spins that start along $y$ turn around $x$ almost only because of the field", 0, np.ptp(angles), 0.01)
    fields = {r["measurement"]: 1000 * r["field_khz"] for r in read("early.csv") if r["axes"] == "xy" and r["reversed"] == "none"}
    words("so the field was stronger than printed.", 95, fields["second"], 105)
    number("half of its last printed digit changes their calculated mean spin by up to {0.75}.", half_digit["plus_y"])


def adjusted_inputs(claims):
    """Sentences about the fits, for both measurements and all three assumptions about the phases."""
    number, words = claims.number, claims.words
    curves, halves, fits = fitted(), fitted(HALVES), read("fits.csv")
    size = {(r["measurement"], r["phases"], r["fit"]): table2.average(lambda a: curves[r["phases"], r["fit"], a], MEASUREMENTS[r["measurement"]]) for r in fits}
    phases = sorted({r["phases"] for r in fits})

    for extreme in (min, max):
        for text in ("About five error bars remain in both.", "about five error bars remain in both measurements."):
            words(text, 4.4, extreme(spin for (_, _, fit), (spin, _) in size.items() if fit == "constants"), 5.5)
        words("which itself hardly improves", 0.9, extreme(size["first", p, "constants"][0] / size["first", p, "printed"][0] for p in phases), 1.1)
        words("remove much of the deviation of the second measurement, but little of the first.", 0.3, extreme(1 - size["second", p, "constants"][0] / size["second", p, "printed"][0] for p in phases), 0.6)
    words("The mean spin comes closer, but after 3 ms", 0, min(size[m, p, "constants"][0] - size[m, p, "fluctuations"][0] for m in MEASUREMENTS for p in phases), 5)
    low = [(measured([a])[a] - curves[p, "fluctuations", a])[TIMES >= 3, 3].mean() for p in phases for a in ("x", "plus_x")]
    for text in ("the total spin remains too small by {0.2} to {0.3} for spins that start along $-x$ or $+x$.", "stays too small by {0.2} to {0.3} after 3 ms."):
        number(text, min(low), max(low))

    both = [r for r in fits if r["fit"] == "both"]
    share = [100 * r["spread_factor"] for r in both]
    for text in ("The fits then choose {43} to {62}% of the calibrated differences, for both measurements and for all three assumptions about the phases.",
                 "the fits choose {43} to {62}% of the calibrated differences."):
        number(text, min(share), max(share))
    for text in ("and if the couplings differ from each other by only about half of the calibrated amount.", "if the couplings also differ from each other by about half of the calibrated amount.",
                 "and the couplings differ by only about half of the calibrated amount"):
        words(text, 40, np.mean(share), 60)
    alone = [size[m, p, fit][0] / size[m, p, "both"][0] for m in MEASUREMENTS for p in phases for fit in ("fluctuations", "spread")]
    words("Neither change is enough alone.", 1.2, min(alone), 3)
    words("These fits adjust seven inputs", 7, max(r["fitted_inputs"] for r in both), 7)
    words("Even then most values lie outside their error bars.", 0, max(inside(curves[p, "both", a], a) for p in phases for a in FIRST + SECOND) / 51, 0.5)
    for extreme in (min, max):
        words("Then two to four error bars remain for the mean spin", 1.8, extreme(spin for (_, _, fit), (spin, _) in size.items() if fit == "both"), 4)
        words("and the total spin deviates by about 0.05.", 0.035, extreme(total for (_, _, fit), (_, total) in size.items() if fit == "both"), 0.065)
    ratio = [angle(halves[p, "both", a])[-1] / angle(halves[p, "printed", a])[-1] for p in phases for a in FIRST + SECOND]
    words("enclose at 4 ms on average only about half of the angle that follows from the calibrated couplings.", 0.4, np.mean(ratio), 0.6)
    stored = traces(FIRST) | traces(SECOND)
    largest = max(abs(curves[p, "printed", a] - stored["individual", name, a]).max() for p, name in ((1, "printed"), (0, "zero")) for a in FIRST + SECOND)
    words("The random trajectories agree within about 0.03 with the matrix product states for individual couplings", 0, largest, 0.035)


def published_inputs(claims):
    """Sentences about the inputs of the published curves."""
    ions = read("calibration60.csv")
    for r in read("published_inputs.csv"):
        model = {m: name for name, m in GROUPS.items()}[r["groups"]]
        couplings, phases = (np.array([r[name.format(k + 1)] for k in range(int(r["groups"]))]) for name in ("g_{}_khz", "phase_{}_pi"))
        for text in ("The microwave field is {85} Hz, which the paper rounds to {0.09} kHz.", "with unrounded inputs ({85} Hz, printed as {0.09} kHz)"):
            claims.number(text, 1000 * r["field_khz"], r["field_khz"])
        for text in ("They use the unrounded field and couplings, which agree with the printed values after rounding.", "The couplings are not rounded either."):
            claims.words(text, 0, abs(couplings.round(2) - PRINTED[model]).max(), 1e-9)
        if model != "equal":  # only differences of the phases matter
            label = f"group{GROUPS[model]}"
            printed = np.array([next(i[f"phase_{label}_pi"] for i in ions if i[label] == k + 1) for k in range(len(phases))])
            claims.words("All motional phases have the opposite sign.", 0, abs(phases - phases.mean() + printed - printed.mean()).max(), 0.002)


if __name__ == "__main__":
    sys.exit(main())
