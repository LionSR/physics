"""Test the tables and numbers of supplementary/panels.md and supplementary/checks.md.

usage: checks.py

Every line below quotes one of the two files. The check fails if the text has changed, or if a number does not follow from data/.
"""
import sys
from math import hypot

import numpy as np

from common import ROOT, Claims, read
from compare import PULSE, TIMES, noise, predict, tables
from fig02_light import DISPLACEMENTS, correlations, measured as measured_pairs
from fig03_steps import STEPS
from table01_values import short
from table02_errors import QUANTITIES, twenty_sites

FILES = ("supplementary/panels.md", "supplementary/checks.md")
NAMES = {"staggered": "Staggered sum", "doublons": "Doublon density", "eta": "Strength of η pairing $e$", "distance1": "Part from nearest neighbours",
         "distance2": "Part from distance two", "beyond": "Part beyond distance two"}
MEASURED, CIRCUITS = tables()
LATER = ("pulse", "relax1", "relax2")


def value(circuit, time, name):
    """Mean of the two clusters."""
    return predict(CIRCUITS, circuit, time, name)[0]


def distance(stage, name, circuit):
    """Measured minus calculated value in standard errors. The name of the quantity may end in `_mitigated`."""
    x, error = MEASURED[stage, name]
    return (x - value(circuit, TIMES.get(stage, PULSE), name)) / error


def difference(first, second):
    """Difference of two values with independent errors."""
    return first[0] - second[0], hypot(first[1], second[1])


def digits(x, n=3):
    """A number with `n` decimals. A rounded zero has no sign."""
    text = f"{x:.{n}f}"
    return text.lstrip("-") if float(text) == 0 else text.replace("-", "\N{MINUS SIGN}")


def row(*cells):
    return "| " + " | ".join(cells) + " |"


def averages():
    """All measured and calculated averages at the four times."""
    for name, label in NAMES.items():
        for k, (stage, time) in enumerate(TIMES.items()):
            mitigated = MEASURED.get((stage, f"{name}_mitigated"))
            cells = [label if k == 0 else "", f"{time:g}", short(*MEASURED[stage, name]), short(*mitigated) if mitigated else ""]
            yield row(*cells, *(digits(value(c, time, name)) for c in ("light-2", "dark-2", "light-12")))


def single_displacements():
    """Pair correlation after the pulse for single displacements, on both clusters."""
    pairs, _ = measured_pairs()
    clusters = {(r["cluster"], r["circuit"], r["step"], int(r["x"]), int(r["y"])): r["value"] for r in read("displacements.csv") if r["boundaries"] == "all"}
    for x, y in DISPLACEMENTS:
        cells = [digits(clusters[c, name, 2, x, y], 4) for name in ("light-2", "dark-2") for c in ("4x4", "tilted")]
        yield row(f"$({x}, {y})$", short(*pairs[x, y]), *cells, digits(correlations()["light-12", (x, y)][0], 4))


def directions():
    """Correlation of nearest neighbours along and across a field along x."""
    bonds = "bond_x", "bond_y"
    for label, stage in (("Raw value before the pulse", "before"), ("Raw value after the pulse", "horizontal")):
        yield row(label, *(short(*MEASURED[stage, n]) for n in bonds))
    for label, circuit, time in (("Prepared state", "light-2", 0), ("Exact circuit", "horizontal-2", PULSE), ("Circuit without light", "dark-2", PULSE),
                                 ("Pulse in 12 steps", "horizontal-12", PULSE), ("12 steps without light", "dark-12", PULSE)):
        yield row(label, *(digits(value(circuit, time, n), 4) for n in bonds))


def horizontal():
    """The other averages for the field along x."""
    for name, label in NAMES.items():
        yield row(label, short(*MEASURED["horizontal", name]), *(digits(value(c, PULSE, name)) for c in ("horizontal-2", "dark-2", "horizontal-12")))


def lengths():
    """End of the pulse for every number of steps."""
    for name in ("staggered", "doublons", "eta", "distance1", "distance2"):
        for light, label in (("light", "on"), ("dark", "off")):
            yield row(NAMES[name] if light == "light" else "", label, *(digits(value(f"{light}-{m}", PULSE, name)) for m in STEPS))


def later():
    """Staggered sum one and two steps after the pulse for the numbers of steps that reach both times."""
    for time in list(TIMES.values())[2:]:
        for light, label in (("light", "on"), ("dark", "off")):
            yield row(f"{time:g}" if light == "light" else "", label, *(digits(value(f"{light}-{m}", time, "staggered")) for m in STEPS if m != 3))


def signs():
    """Staggered sum after the pulse for both signs of the hopping."""
    for m, label in ((2, "Two steps"), (12, "12 steps")):
        for circuit, sign in (("light", "$+t$"), ("flipped", "$-t$")):
            yield row(label if circuit == "light" else "", sign, *(digits(value(f"{circuit}-{m}", t, "staggered")) for t in list(TIMES.values())[2:]))


def published():
    """Published exact values of the 4 x 4 cluster and the averages over all sites calculated here."""
    ours = {(r["step"], r["x"], r["y"]): r["value"] for r in read("displacements.csv") if r["boundaries"] == "periodic"}
    for r in read("published_exact.csv"):  # the published quantity contains the factor (-1)^(x+y)
        yield r["figure"], 0, (1, 0), r["value"], -ours[0, 1, 0]
    for r in read("published_steps.csv"):
        x, y = int(r["x"]), int(r["y"])
        yield r["figure"], int(r["step"]), (x, y), r["value"], ours[r["step"], (x + 1) % 4 - 1, (y + 1) % 4 - 1]  # the same site


def exact_values():
    for figure, step, r, theirs, ours in published():
        yield row(figure, str(step), f"$({r[0]}, {r[1]})$", digits(theirs, 7), digits(ours, 7))


def size_changes():
    """Changes from 16 to 20 sites with the differences between the two clusters of 16 sites, by circuit, time and quantity."""
    for circuit in ("light-2", "dark-2"):
        for step, (stage, time) in zip((0, 2, 3, 4), TIMES.items()):
            for name, change in twenty_sites(circuit, step).items():
                yield circuit, stage, name, change, predict(CIRCUITS, circuit, time, name)[1]


def sizes():
    """Change from 16 to 20 sites, with the difference between the two clusters of 16 sites in brackets."""
    changes = {tuple(key): f"{digits(change, 4)} ({spread:.4f})" for *key, change, spread in size_changes()}
    for name, label in QUANTITIES.items():
        for stage, time in TIMES.items():
            yield row(label if time == 0 else "", f"{time:g}", *(changes[c, stage, name] for c in ("light-2", "dark-2")))


def clusters():
    """Values on both clusters."""
    for name, label in QUANTITIES.items():
        for time in TIMES.values():
            cells = [digits(CIRCUITS[circuit, time, name][c], 4) for circuit in ("light-2", "dark-2") for c in ("4x4", "tilted")]
            yield row(label if time == 0 else "", f"{time:g}", *cells)


def fractions():
    """Noise as one fraction, set by the doublon density."""
    for stage, fraction, width, estimate, error, raw, raw_error in noise(MEASURED, CIRCUITS):
        yield row(f"{TIMES[stage]:g}", short(fraction, width), short(estimate, error), short(raw, raw_error))


TABLES = (averages, single_displacements, directions, horizontal, lengths, later, signs, exact_values, sizes, clusters, fractions)


def damping(stage, circuit):
    """Chi-square of the parts from nearest neighbours and distance two after multiplying both calculated values by the best factor."""
    points = [(*MEASURED[stage, name], value(circuit, TIMES[stage], name)) for name in ("distance1", "distance2")]
    factor = sum(x * p / e**2 for x, e, p in points) / sum(p**2 / e**2 for _, e, p in points)
    return sum(((x - factor * p) / e) ** 2 for x, e, p in points)


def after(circuit, name):
    """Values of a circuit from the end of the pulse on."""
    return [value(circuit, t, name) for c, t, n in CIRCUITS if (c, n) == (circuit, name) and t >= PULSE]


def rise(circuit, name="staggered"):
    """Change of a quantity during the pulse."""
    return value(circuit, PULSE, name) - value("light-2", 0, name)


def share(steps, time):
    """Increase of the staggered sum without light, relative to that with light, for a number of steps in the pulse."""
    start = value("light-2", 0, "staggered")
    return (value(f"dark-{steps}", time, "staggered") - start) / (value(f"light-{steps}", time, "staggered") - start)


def panels(claims):
    """Numbers in the text of panels.md."""
    number, words = claims.number, claims.words

    def errors(text, *pairs):
        """The text occurs with every value and its error in the place of the braces."""
        text = text.format(*(short(*p) for p in pairs))
        claims.report(text in claims.text, text, "values with errors")

    inside = [abs(distance(s, n, "light-2")) <= 1 for s in TIMES for n in ("staggered", "doublons")]
    words("It lies outside the error bars of all eight raw values of the staggered sum and the doublon density", 0, sum(inside), 0)
    words("for the last doublon density only just", 1, abs(distance("relax2", "doublons", "light-2")), 1.1)
    inside = [abs(distance(s, f"{n}_mitigated", "light-2")) <= 1 for s in TIMES for n in ("staggered", "doublons")]
    words("Of the eight mitigated values it misses only the last staggered sum", 7, sum(inside), 7)
    number("it misses only the last staggered sum, by {1.3} error bars.", distance("relax2", "staggered_mitigated", "light-2"))
    ratios = [100 * value("dark-2", TIMES[s], "staggered") / value("light-2", TIMES[s], "staggered") for s in LATER]
    number("The staggered sum is {65}% of that of the exact circuit after the pulse, and {88}% and {84}% of it one and two steps later. "
           "Its increase during the pulse is {57}% of that with light.", *ratios, 100 * rise("dark-2") / rise("light-2"))
    number("The mitigated staggered sums at these three times differ from this circuit by {2.0}, {0.7} and {1.5} error bars. "
           "The mitigated doublon densities lie {16}, {7} and {7} error bars above it, and the raw doublon density after the pulse lies {12} standard errors above 1/4.",
           *(abs(distance(s, "staggered_mitigated", "dark-2")) for s in LATER), *(distance(s, "doublons_mitigated", "dark-2") for s in LATER),
           (MEASURED["pulse", "doublons"][0] - 0.25) / MEASURED["pulse", "doublons"][1])
    excess = [difference(MEASURED[s, "staggered"], MEASURED["before", "staggered"]) for s in LATER[1:]]
    number("the raw staggered sum lies {1.7} and {1.9} standard errors above the raw value before the pulse.", *(x / e for x, e in excess))
    gaps = [MEASURED[s, "doublons"][0] - MEASURED[s, "eta"][0] for s in TIMES]
    gaps += [value(c, t, "doublons") - value(c, t, "eta") for c in ("light-2", "dark-2", "light-12") for t in TIMES.values()]
    words("The measured and the calculated states have $e<d$ at all four times.", 0.01, min(gaps), 1)
    number("the exact circuit has a staggered sum of $-{0.008}$ and $e={0.201}$.", -value("light-2", PULSE / 2, "staggered"), value("light-2", PULSE / 2, "eta"))
    number("$e$ of the exact circuit grows from {0.100} to {0.121} without a field. This is an effect of the long steps. "
           "In 12 steps it changes only from {0.122} to {0.123}.", *(value(c, t, "eta") for c in ("light-2", "light-12") for t in (PULSE, 2 * PULSE)))
    density, total, nearest = (after("light-12", n) for n in ("doublons", "staggered", "distance1"))
    number("The doublon density varies between {0.19} and {0.29}, the staggered sum between {0.14} and {0.33}, and the part from nearest neighbours "
           "between $-{0.01}$ and {0.19}. Without light the doublon density stays between {0.05} and {0.06}, and the staggered sum between {0.10} and {0.11}.",
           min(density), max(density), min(total), max(total), -min(nearest), max(nearest), *(f(after("dark-12", n)) for n in ("doublons", "staggered") for f in (min, max)))
    number("the staggered sum changes by at most {0.0037} at the four measured times.",
           max(abs(value("light-24", t, "staggered") - value("light-12", t, "staggered")) for t in TIMES.values()))

    words("the calculated part from nearest neighbours agrees with the raw value", 0, abs(distance("pulse", "distance1", "light-2")), 1)
    number("the raw part from distance two is {0.59} of the calculated one.", MEASURED["pulse", "distance2"][0] / value("light-2", PULSE, "distance2"))
    number("with a chi-square of {11.2} for one degree of freedom.", damping("pulse", "light-2"))
    number("The raw part from distance two lies {5.0} standard errors above this circuit after the pulse, and {0.9} and {1.6} one and two steps later. "
           "The raw part from nearest neighbours lies {10.9} and {9.1} standard errors below it one and two steps after the pulse.",
           *(distance(s, "distance2", "dark-2") for s in LATER), *(-distance(s, "distance1", "dark-2") for s in LATER[1:]))
    number("It leaves a chi-square of {9.8} and {13.8}, against {1.2} and {1.4} for the exact circuit",
           *(damping(s, c) for c in ("dark-2", "light-2") for s in LATER[1:]))
    pairs, _ = measured_pairs()
    diagonal = {c: correlations()[c, (1, 1)][0] - correlations()[c, (1, -1)][0] for c in ("light-2", "dark-2")}
    errors("The correlation is more negative across the field than along it, by {} in the raw data", difference(pairs[1, 1], pairs[1, -1]))
    number("in the raw data and by {0.012} in the exact circuit.", diagonal["light-2"])
    words("Without light the two diagonals are equivalent.", -1e-6, diagonal["dark-2"], 1e-6)
    gains = [difference(MEASURED[s, "beyond"], MEASURED["pulse", "beyond"]) for s in LATER[1:]]
    errors("The raw part beyond distance two grows by {} and {} in one and two steps after the pulse", *gains)
    for x, e in gains:
        words("in one and two steps after the pulse, about one standard error", 0.8, x / e, 1.2)
    for circuit, low, high in (("light-2", 0, 1), ("dark-2", -1, 0)):
        for t in (1.5 * PULSE, 2 * PULSE):
            words("In the calculation it grows only with light.", low, value(circuit, t, "beyond") - value(circuit, PULSE, "beyond"), high)
    errors("The part from all larger distances is {}, {} and {} in the raw data at the three times", *(MEASURED[s, "larger"] for s in LATER))
    growth = [difference(MEASURED[s, "larger"], MEASURED["pulse", "larger"]) for s in LATER[1:]]
    words("so its growth is much smaller than the error", 0, max(x / e for x, e in growth), 0.4)
    number("In the exact circuit it is {0.236}, {0.280} and {0.248}, and without light {0.072}, {0.088} and {0.079}.",
           *(value(c, TIMES[s], "distance2") + value(c, TIMES[s], "beyond") for c in ("light-2", "dark-2") for s in LATER))
    number("falls from {0.148} to {0.025} in the first step after the pulse. Without light it stays at {0.178} and {0.180}.",
           *(value(c, TIMES[s], "distance1") for c in ("light-2", "dark-2") for s in LATER[:2]))
    number("At the two later times it is then {0.077} and {0.094}, more than the {0.052} directly after the pulse.",
           *(value("light-12", TIMES[s], "distance1") for s in ("relax1", "relax2", "pulse")))
    number("the parts from distance two on our two lattices differ by {0.020} and {0.019}", *(predict(CIRCUITS, "light-2", TIMES[s], "distance2")[1] for s in LATER[1:]))
    number("Without light the part from distance two reaches {0.114} after the first step", value("dark-2", PULSE / 2, "distance2"))

    diagonal_field = (value("light-2", PULSE, "bond_x") + value("light-2", PULSE, "bond_y")) / 2
    diagonal_field_raw = (MEASURED["pulse", "bond_x"][0] + MEASURED["pulse", "bond_y"][0]) / 2
    number("The correlation along the field is {2.6} times that for the diagonal field, and {1.9} times in the raw data.",
           value("horizontal-2", PULSE, "bond_x") / diagonal_field, MEASURED["horizontal", "bond_x"][0] / diagonal_field_raw)
    number("Along the field the raw value lies {5.9} standard errors above this circuit, which noise cannot explain. "
           "Across the field it lies {11.5} standard errors below.", distance("horizontal", "bond_x", "dark-2"), -distance("horizontal", "bond_y", "dark-2"))
    errors("The difference between the two directions is {} after the pulse and only {} before it.",
           *(difference(MEASURED[s, "bond_x"], MEASURED[s, "bond_y"]) for s in ("horizontal", "before")))
    number("the field lowers the correlation across it, from {0.045} without light to {0.001}.", value("dark-2", PULSE, "bond_y"), value("horizontal-2", PULSE, "bond_y"))
    words("The doublon density again lies far above the circuit without light.", 10, distance("horizontal", "doublons", "dark-2"), 100)
    number("its raw value lies {4.0} standard errors below the exact circuit", -distance("horizontal", "distance2", "horizontal-2"))
    words("and agrees with the circuit without light", 0, abs(distance("horizontal", "distance2", "dark-2")), 1)
    kept = [MEASURED["horizontal", n][0] / value("horizontal-2", PULSE, n) for n in ("distance2", "distance1")]
    words("the noise reduces it much more than the part from nearest neighbours", 0, kept[0] / kept[1], 0.5)

    number("the doublon density without light rises only from {0.040} to {0.057}. The larger rise in two steps, to {0.160}",
           value("dark-2", 0, "doublons"), value("dark-24", PULSE, "doublons"), value("dark-2", PULSE, "doublons"))
    words("The staggered sum also rises without light for every number of steps.", 0.01, min(rise(f"dark-{m}") for m in STEPS), 1)
    number("In 24 steps this rise is {19}% of the one in two steps, but still {54}% of the rise with light.",
           100 * rise("dark-24") / rise("dark-2"), 100 * rise("dark-24") / rise("light-24"))
    kept = [100 * value("light-24", TIMES[s], "staggered") / value("light-2", TIMES[s], "staggered") for s in LATER]
    number("With 24 steps it is {87}% and {79}% of the value with two steps, compared with {35}% directly after the pulse.", *kept[1:], kept[0])
    number("The rise without light is then {14}% and {24}% of the rise with light, compared with {84}% and {78}% in two steps.",
           *(100 * share(m, TIMES[s]) for m in (24, 2) for s in LATER[1:]))
    number("is $-{2.4588}t$, the mean over both lattices and all boundary conditions", -np.mean([r["energy"] for r in read("prepared.csv")]))
    energies = [x for n in ("energy_raw", "energy_mitigated") for x in MEASURED["before", n]]
    number("The paper reports $-{2.36}({2})t$ raw and $-{2.43}({4})t$ mitigated on 36 sites", -energies[0], 100 * energies[1], -energies[2], 100 * energies[3])


def tests(claims):
    """Numbers in the text of checks.md."""
    number, words = claims.number, claims.words
    deviations = {figure: abs(theirs - ours) for figure, _, _, theirs, ours in published()}
    same = [deviations.pop(f) for f in ("S22(a)", "S24(a)", "S24(e)")]
    words(r"and the values agree within $3\times10^{-8}$", 0, max(same), 3e-8)
    words(r"the averages differ by at most $3.4\times10^{-4}$", 0, max(deviations.values()), 3.4e-4)
    number("Our average on 16 sites is {0.0174}.", value("light-2", 0, "bond_x"))
    worst = [r["max_difference"] for r in read("quspin_check.csv")]
    number(r"The largest difference in {128} sets of correlations is ${2.8}\times10^", len(worst), max(worst) * 1e15)
    steps = [r["circuit"].endswith("-2") for r in read("displacements.csv")]
    number("which are {384} of the {576} rows. The other {192} rows belong to circuits with 12 steps", sum(steps), len(steps), len(steps) - sum(steps))
    angles = {(r["group"], r["name"]): r["value"] for r in read("angles.csv")}
    hop = angles["step 1", "hopping_re"] + 1j * angles["step 1", "hopping_im"]
    number(r"half of the hopping gates have the angle ${0.8882}\tau$ of the pulse", abs(hop))
    released = {}
    for r in read("pair_map.csv"):
        key = r["stage"], abs(r["x"]) + abs(r["y"])
        released[key] = released.get(key, 0) - (-1) ** (r["x"] + r["y"]) * r["value"]
    words("the two agree to rounding", 0, max(abs(released[s, d] - MEASURED[s, f"distance{d}"][0]) for s in TIMES for d in (1, 2)), 1e-12)
    prepared = read("prepared.csv")
    number(r"The norm of the prepared state differs from one by ${9}\times10^", 1e15 * max(abs(r["norm"] - 1) for r in prepared))
    single = [[r["staggered_after_pulse"] for r in prepared if r["cluster"] == c] for c in ("4x4", "tilted")]
    number("lies between {0.366} and {0.403} for the four combinations of boundaries on the 4 × 4 lattice, and between {0.371} and {0.394} on the tilted one. "
           "The average over the four combinations reduces the difference between the lattices to {0.0004}.",
           *(f(x) for x in single for f in (min, max)), predict(CIRCUITS, "light-2", PULSE, "staggered")[1])
    changes = list(size_changes())
    number("In {23} of the {32} cases the change is larger", sum(abs(c) > s for *_, c, s in changes), len(changes))
    relative = {(circuit, stage, name): abs(c) / MEASURED[stage, name][1] for circuit, stage, name, c, _ in changes}
    for text in ("From 16 to 20 sites the averages change by less than the statistical errors of the raw values", "All changes are smaller than the standard errors of the raw values."):
        words(text, 0, max(relative.values()), 1)
    number("The largest one is {0.65} of a standard error", max(relative.values()))
    largest = max(relative, key=relative.get)
    words("for nearest neighbours without light at the last time.", 1, largest == ("dark-2", "relax2", "distance1"), 1)
    number("gives {0.3844142} for the staggered sum after the pulse on the 4 × 4 lattice, and we obtain the same number.", CIRCUITS["light-2", PULSE, "staggered"]["4x4"])
    number("our mean of the two lattices is {0.3842}.", value("light-2", PULSE, "staggered"))

    estimates = {stage: numbers for stage, *numbers in noise(MEASURED, CIRCUITS)}
    _, _, estimate, _, raw, error = estimates["before"]
    number("Before the pulse it is too high by {4.4} standard errors.", (estimate - raw) / error)
    fraction, width = estimates["pulse"][:2]
    parts = [((1 - fraction) * v, width * v) for v in (value("light-2", PULSE, n) for n in ("distance1", "distance2"))]
    text = ("The same fraction gives {} for the part from nearest neighbours after the pulse, below the raw {}, and {} for distance two, against {}."
            .format(*(short(*p) for pair in zip(parts, (MEASURED["pulse", "distance1"], MEASURED["pulse", "distance2"])) for p in pair)))
    claims.report(text in claims.text, text, "values with errors")

    words(r"one interaction with the angle $\theta_\mathrm{int}=-0.978$", 0.9775, 2 * angles["preparation", "interaction"], 0.9785)
    words(r"In Eq. (5) the angle is $\theta_{S^x}=-0.0471$.", 0.04705, -angles["preparation", "spin"], 0.04715)
    words(r"the angle $-2\theta_{S^x}=0.0943$", 0.09425, -2 * angles["preparation", "spin"], 0.09435)
    nodes = (np.arange(1000) + 0.5) / 1000 * PULSE / 2  # midpoints of the first step
    average = np.exp(0.5j * np.pi * (1 - np.cos(np.pi / PULSE * nodes))).mean()
    number(r"The program uses $\pm{0.7511}+{0.47413}i$ for the two steps. The averages of $e", hop.real, hop.imag)
    number(r"$ are $\pm{0.7516}+{0.4720}i$.", average.real, average.imag)
    shots = {r["stage"]: r["shots"] for r in read("measured.csv") if r["observable"] == "staggered"}
    number("The release has {225} shots for the circuit with one step after the pulse", shots["relax1"])
    number("The errors are standard errors over {225} to {400} shots.", min(shots.values()), max(shots.values()))


def main():
    claims = Claims()
    claims.text = " ".join(" ".join((ROOT / f).read_text(encoding="utf-8").split()) for f in FILES)
    for table in TABLES:
        for line in table():
            claims.row(line, table.__name__)
    panels(claims)
    tests(claims)
    return claims.finish()


if __name__ == "__main__":
    sys.exit(main())
