"""Recompute the numbers of the paper from the tables in data/ and compare them with the printed ones.

    .venv/bin/python code/figure-reproduction/check_claims.py

The printed numbers are read from paper/main.tex and paper/supplement.tex, so a change of the text
or of the data shows up as FAIL. A number passes if the computed value rounds to it. Claims in words are
checked against the limits that are printed with them. Numbers that this script cannot
recompute are listed at the end. It takes less than a minute and needs no raw data.
"""

import itertools
import math
import sys

import numpy as np
from scipy.stats import chi2

import table01_errors
import table02_local_share
import tableS1_random_model as tableS1
import tableS2_exact_errors as tableS2
import tableS3_line_sums as tableS3
import tableS4_open_lattices as tableS4
import tableS5_clusters as tableS5
import tableS6_pairs_and_charges as tableS6
from hdlines import small_systems, tables
from hdlines.lattice import ALL_TIMES, EARLY, LATE, LATEST, bonds, constrained_pairs, relative_rms, value_names
from hdlines.random_model import SMALLEST_DENSITY
from hdlines.torus import Torus
from paper import Report
from results import (
    CLUSTERS,
    LARGER,
    SETS,
    cluster_line,
    cluster_line_with_pair,
    deviation,
    exact,
    exact_error,
    ion_line,
    join,
    lower,
    measured,
    open_line,
    published,
    published_raw,
    random,
    second_run,
    share_in_band,
    summed,
    tensor,
    time_average,
    upper,
)


def percent(value, error=None):
    return 100 * value if error is None else (100 * value, 100 * error)


def excess(L, flux, U, window="late"):
    """Reweighted shots against the second run of the random model."""
    (row,) = tables.read("excess.csv", size=L, flux=flux, U=U, window=window)
    return row


def late_sum_of_all(L, flux, U):
    """Late-time sum of the line reweighted with all neighbour constraints, and its error."""
    rows = tables.read("line_sums.csv", size=L, flux=flux, U=U, series="all")
    return time_average(rows, "line_sum", "error", (LATE[0], LATE[-1]))


def excess_of_all(L, flux, U):
    """Relative excess of this sum over that of the random model with the same constraints, and its error."""
    value, error = late_sum_of_all(L, flux, U)
    model = summed(random["all_neighbours"], L, flux, U, LATE)
    return value / model - 1, error / model


def flux_ratio(lines, t):
    """Summed line with flux over that without, on 6 x 6 sites at U = 0."""
    return summed(lines, 6, "pi", 0, (t,)) / summed(lines, 6, "0", 0, (t,))


def abstract_and_introduction(report):
    late = [deviation(random["paper"], published, L, flux, U, LATE) for L, flux in SETS for U in (0, 4)]
    report.statement(
        "reproduce the late-time lines of the first experiment at weak and intermediate interaction", max(late), 0, 0.2
    )
    shuffled = [
        tables.read("trapped_ion_shuffled.csv", U=U, source="device", selection="all", first_time=1, distance=3)[0]
        for U in (0, 4)
    ]
    report.statement(
        "leaves the late-time lines of the second experiment unchanged within errors",
        min(float(chi2.sf(r["chi2"], 3)) for r in shuffled),
        0.05,
        1,
    )
    singlets = [tableS4.share(state, 4, flux, "line") for state in tableS4.STATES for flux in FLUXES]
    triplets, growth = local_average_shares()
    report.statement(
        "local averages determine most of the line at intermediate interaction", min(*singlets, *triplets), 0.75, 1
    )
    open_growth = [growth_in_random(state, flux) for state in tableS4.STATES for flux in FLUXES]
    report.statement("the second cause accounts for most of the growth", min(*open_growth, *growth), 0.85, 1)


def results(report):
    """Claims in words of the Results and the Discussion, and the two tables of the main text."""
    main_tables(report)
    lines_of_the_72_qubits(report)
    states_without_noise(report)
    trapped_ion_claims(report)


def main_tables(report):
    for label, table in (("tab:errors", table01_errors), ("tab:share", table02_local_share)):
        for name, values in table.rows():
            report.table(label, name, values)


def lines_of_the_72_qubits(report):
    late = [(6, flux, U) for flux in ("0", "pi") for U in (0, 4)]
    errors = [deviation(random["paper"], published, L, flux, U, LATE) for L, flux in SETS for U in (0, 4)]
    report.statement(
        "these random bitstrings reproduce the published late-time lines at all distances", max(errors), 0, 0.2
    )
    without = [deviation(random["on_site"], published, *s, LATE) for s in late]
    report.numbers(
        r"a random model misses the published lines on $6\times6$ sites at $U=0$ and 4 by {}--{}\%",
        percent(min(without)),
        percent(max(without)),
    )
    ratios = [abs(r["mean_excess"] / r["error"]) for r in (excess(*s) for s in late)]
    report.statement("the reweighted samples and the random model agree within two standard errors", max(ratios), 0, 2)
    report.statement(
        "It almost disappears when these correlations are constrained as well",
        excess_of_all(5, "0", 0)[0] / excess(5, "0", 0)["mean_excess"],
        0,
        0.15,
    )

    errors = {
        name: np.array([deviation(line, exact[target], *s, 0, LATE) for s in SETS])
        for name, line, target in (
            ("published", published, "circuit"),
            ("tensor", tensor, "continuous"),
            ("samples", measured["paper"], "circuit"),
            ("samples_all", measured["all"], "circuit"),
            ("random_all", random["all_neighbours"], "circuit"),
        )
    }
    report.statement("farther than those of a tensor network", min(errors["published"] / errors["tensor"]), 1.5, 5)
    report.statement(
        "Most of this deviation has a simple origin", min(1 - errors["samples_all"] / errors["samples"]), 0.5, 1
    )
    report.statement("the same measured samples come close to the exact line", max(errors["samples_all"]), 0, 0.1)
    report.statement("Random bitstrings with these constraints do equally well", max(errors["random_all"]), 0, 0.1)
    mitigated = mitigated_constraints()
    sentence = "it is smaller without flux and nearly absent with flux"
    for flux, low, high in (("0", 0.45, 0.55), ("pi", 0.9, 1.1)):
        ratio = [mitigated[L, flux][1] / mitigated[L, flux][0] for L in (5, 6)]
        report.statement(sentence, min(ratio), low, high)
        report.statement(sentence, max(ratio), low, high)

    without, with_flux = (summed(exact["circuit"], 6, flux, 0) for flux in FLUXES)
    report.statement("The exact line does not vanish without flux either", without / with_flux, 0.9, 1.1)
    sentence = "Its enhancement by the flux disappears at late times, whereas it persists in the published data"
    report.statement(sentence, max(flux_ratio(exact["circuit"], t) for t in (1.1, 1.15, 1.2)), 0, 1)
    report.statement(sentence, min(flux_ratio(published, t) for t in LATEST), 2, 4)
    report.statement(
        "The exact line does not decay in this way", without / summed(published, 6, "0", 0), 2, 3
    )

    ratio = {s: contrast_row(s, 2)[0] / contrast_row("circuit", 2)[0] for s in ("mitigated", "random_paper")}
    report.statement(
        "It is about half as large in the mitigated data as in the exact circuit", ratio["mitigated"], 0.45, 0.55
    )
    report.statement("and almost zero in the random model", ratio["random_paper"], 0, 0.05)
    for L, words, low, high in (
        (4, "about half of it on 16 sites", 45, 55),
        (5, "a fifth on 25 sites", 18, 22),
        (6, "a few percent on 36 sites", 3, 9),
    ):
        report.statement(words, retained(L, 2)[0], low, high)
    report.statement("takes less than a minute on one processor core", slowest_fit(), 0, 60)


def slowest_fit():
    return max(r["seconds"] for r in tables.read("random_fits.csv", size=6) if r["series"] != "on_site")


def states_without_noise(report):
    shares = {state: [open_share(4, flux, state=state) for flux in FLUXES] for state in tableS4.STATES}
    report.statement(
        "the random configurations give almost the whole line, without and with flux",
        max(abs(x - 1) for x in shares.pop("main")),
        0,
        0.05,
    )
    report.statement(
        "The same holds if the holes start at other positions",
        max(abs(x - 1) for pair in shares.values() for x in pair),
        0,
        0.05,
    )
    report.statement(
        "At $U=4$ the exact line itself grows more slowly than the number of bonds",
        max(growth_with_distance(state, 4, flux) / 5 for state in tableS4.STATES for flux in FLUXES),
        0.8,
        0.95,
    )
    report.statement(
        "the random configurations contain almost all of this growth",
        min(growth_in_random(state, flux) for state in tableS4.STATES for flux in FLUXES),
        0.95,
        1.05,
    )
    for flux in FLUXES:
        report.statement(
            "the line of the random configurations is about a tenth too large", open_share(8, flux) - 1, 0.08, 0.13
        )
    fewer = {U: np.array([1 - 1 / ratio_by_distance(U, flux, "pairs")[-1] for flux in FLUXES]) for U in (0, 4, 8)}
    report.statement(
        "At $U=8$ local averages fix the number of distant pairs less well", min(fewer[8] / fewer[4]), 1.1, 3
    )
    report.statement(
        "pairs at the largest distance are rarer in the exact states than in the random configurations",
        min(fewer[4]),
        0.05,
        0.15,
    )
    sentence = "part of the deficit is present even without interaction"
    report.statement(sentence, min(fewer[0] / fewer[4]), 0.2, 1)
    report.statement(sentence, max(fewer[0] / fewer[4]), 0.2, 1)
    report.statement(
        "the exact lines at $U=4$ grow like the number of bonds or more slowly", growth_over_bonds(), 0.8, 1.02
    )
    sentence = r"for a N\'eel state they give too large a line, above all at $U=8$"
    report.statement(sentence, max(neel_ratios(4)), 1.1, 1.5)
    report.statement(sentence, max(neel_ratios(8)) / max(neel_ratios(4)), 1.1, 1.5)


def trapped_ion_claims(report):
    def shuffled(**choice):
        return tables.read("trapped_ion_shuffled.csv", U=4, source="device", first_time=1, **choice)

    late, right = shuffled(selection="all"), shuffled(selection="right_numbers")
    report.statement(
        "the shuffled bitstrings give the same lines at all three distances within the errors",
        float(chi2.sf(late[0]["chi2"], len(late))),
        0.05,
        1,
    )
    free = [ion_line(0, "exact_circuit", M)[0] for M in (3, 4, 5)]
    report.statement("The exact line also grows without interactions", min(np.divide(free[1:], free[:-1])), 1, 5)
    report.statement(
        "About a fifth of the bitstrings still have the right particle numbers",
        right[0]["units"] / late[0]["units"],
        0.17,
        0.23,
    )
    report.statement(
        "They give larger lines than when shuffled", min(r["value"] / r["shuffled"] for r in right), 1, np.inf
    )
    share, _ = local_average_shares()
    for value in (min(share), max(share)):
        report.statement("give about four fifths of the exact line", value, 0.75, 0.87)
    without = [
        line_and_random(4, M, clusters=c, constraints="paper") for M, c in ((3, CLUSTERS), (4, LARGER))
    ]
    report.statement(
        "Its size and even its sign depend on which neighbour correlations are constrained",
        min((x[1] / x[0]).min() for x in without),
        1,
        1.5,
    )
    line, remainder = growth_with_pair(LATE_IONS)
    report.statement("the exact line doubles from distance 3 to 4 like the number of bonds", float(np.mean(line)), 1.95, 2.05)
    report.statement("whereas the remainder grows less", max(remainder), 1, 1.9)
    sentence = "Earlier, for $0.6\\le t\\le1.2$, both grow faster than the number of bonds"
    early_line, early_remainder = growth_with_pair(EARLIER_IONS)
    report.statement(sentence, min(*early_line, *early_remainder), 2, np.inf)
    sentence = "The faster growth of the remainder is transient and appears only with the interaction"
    report.statement(sentence, max(remainder), 0, 2)
    report.statement(sentence, max(max(growth_with_pair(w, U=0)[1]) for w in (EARLIER_IONS, LATE_IONS)), 0, 2)
    rows = [(name.split(",")[0], values[:2]) for U, name, values in tableS6.rows() if U == 4]
    sentence = "random configurations give almost the whole line for singlets but less for triplets"
    report.statement(sentence, min(min(v) for name, v in rows if name == "singlets"), 95, 105)
    report.statement(sentence, max(max(v) for name, v in rows if name == "triplets"), 75, 95)
    report.statement("They leave about a fifth of it open in the trapped-ion state", 1 - float(np.mean(share)), 0.15, 0.25)


def bond_counting(report):
    rows = {(r["U"], r["distance"]): r for r in tables.read("bond_count.csv")}
    lost = [1 - rows[U, 3]["bonds_with_two_spins"] for U in (0, 4, 8)]
    report.statement("about three quarters of the $M-2$ inner bonds vanish", float(np.mean(lost)), 0.7, 0.8)
    antiperiodic, periodic = small_systems.ring_line(-1), small_systems.ring_line(1)
    report.numbers("the line between the two holes is ${}$, ${}$ and ${}$ at distances $M=3,4,5$", *antiperiodic)
    report.statement(
        "With periodic boundary conditions, the values are a quarter larger",
        float((periodic / antiperiodic).mean() - 1),
        0.2,
        0.3,
    )
    largest = max(
        abs(rows[U, M]["line_per_bond"] - rows[U, M]["mean_3_to_9"]) / rows[U, M]["error"]
        for U in (0, 4, 8)
        for M in range(3, 10)
    )
    for sentence in (
        "without magnetic flux and at the latest time, the line averaged over pairs and divided by $M-2$ does not depend "
        "on distance within the errors",
        "the line averaged over pairs and divided by $M-2$ does not depend on distance within the errors for $3\\le M\\le9$",
    ):
        report.statement(sentence, largest, 0, 2)
    r = rows[0, 10]
    report.numbers(
        "the $U=0$ value is ${}$ instead of ${}$",
        (r["line_per_bond"], r["error"]),
        (r["mean_3_to_9"], r["mean_error"]),
    )


def random_bitstrings(report):
    report.numbers(r"fix all $\langle Z\rangle$ ({} values on $6\times6$ sites)", 2 * 36)
    report.numbers("for both spins of each site (together {} values)", len(constrained_pairs(6)))
    late = {
        (L, flux, U): deviation(random["paper"], published, L, flux, U, LATE) for L, flux in SETS for U in (0, 4, 8)
    }
    key, half = (6, "0", 4), []
    for t in (0.55, 1.2):
        half.append(relative_rms(published[*key, t] + (upper[*key, t] - lower[*key, t]) / 2, published[*key, t]))
    report.numbers(
        r"the deviation rises from {}\% at $t=0.55$ to {}\% at $t=1.2$, while the half-width of the published band widens from {}\% to {}\%",
        *[percent(deviation(random["paper"], published, *key, (t,))) for t in (0.55, 1.2)],
        *map(percent, half),
    )

    late_zero = share_in_band(second_run, [(6, flux, 0) for flux in ("0", "pi")], LATE)
    report.numbers(
        r"on $6\times6$ sites at $U=0$, the random model lies inside this band at {}\% of the points",
        percent(late_zero),
    )
    shares = [
        share_in_band(second_run, [(L, flux, U) for L, flux in SETS], times) for times in (LATE, EARLY) for U in (4, 8)
    ]
    report.numbers(
        r"it does so at {}\% of late-time points for $U=4$ and {}\% for $U=8$, and at {}\% and {}\% at early times, $0.25\le t\le0.5$",
        *map(percent, shares),
    )
    report.numbers(
        r"the late-time shares drop to {}\% without and {}\% with flux",
        *[percent(share_in_band(second_run, [(5, flux, 0)], LATE)) for flux in ("0", "pi")],
    )

    four = [excess(6, flux, U) for U in (0, 4) for flux in ("0", "pi")]
    values = [(r["mean_excess"], r["error"]) for r in four]
    report.numbers(
        r"by {}\% without and {}\% with flux at $U=0$, and by ${}$\% and ${}$\% at $U=4$, or at most {} standard errors",
        *[percent(*v) for v in values],
        max(abs(v / e) for v, e in values),
    )
    averages = sum((v / e) ** 2 for v, e in values)
    report.numbers(
        r"The {} single times give $\chi^2={}$ for {} degrees of freedom, and the four averages give $\chi^2={}$ for 4 ($p={}$)",
        sum(r["times"] for r in four),
        sum(r["chi2"] for r in four),
        sum(r["times"] for r in four),
        averages,
        float(chi2.sf(averages, 4)),
    )
    needed = {
        (L, flux): summed(exact["circuit"], L, flux, 0, LATE) / summed(random["paper"], L, flux, 0, LATE) - 1
        for L, flux in SETS
    }
    report.numbers(
        r"exceeds the random model by {}\% without and {}\% with flux",
        percent(needed[6, "0"]),
        percent(needed[6, "pi"]),
    )
    report.numbers(
        r"two standard errors are {}\% and {}\% of these differences",
        *[percent(2 * values[k][1] / needed[6, f]) for k, f in enumerate(("0", "pi"))],
    )
    report.numbers(r"by {}\% on average over the four data sets ($\chi^2={}$ for {})", *raw_excess())
    small = [excess(5, flux, U) for U in (0, 4) for flux in ("0", "pi")]
    values, ratios = (
        [percent(r["mean_excess"], r["error"]) for r in small],
        [r["mean_excess"] / r["error"] for r in small],
    )
    report.numbers(
        r"At $U=0$ it reaches {}\% without flux and {}\% with flux ({} and {} standard errors), whereas the exact result requires {}\% and {}\%",
        *values[:2],
        *ratios[:2],
        percent(needed[5, "0"]),
        percent(needed[5, "pi"]),
    )
    report.numbers(
        r"At $U=4$ it is {}\% without flux ({} standard errors) and {}\% with flux", values[2], ratios[2], values[3]
    )
    with_all = {(L, flux, U): excess_of_all(L, flux, U) for L, flux in SETS for U in (0, 4)}
    rest = percent(*with_all.pop((5, "0", 0)))
    report.numbers(r"lowers the {}\% value to {}\%", values[0], rest)
    report.numbers(
        r"the two then agree within {}\% (errors of {}\% to {}\%)",
        percent(max(abs(v) for v, _ in with_all.values())),
        percent(min(e for _, e in with_all.values())),
        percent(max(e for _, e in with_all.values())),
    )

    early = [deviation(random["paper"], published, L, flux, U, EARLY) for L, flux in SETS for U in (0, 4, 8)]
    report.numbers(
        r"the published lines deviate from the random model by {}--{}\%",
        percent(min(early)),
        percent(max(early)),
    )
    row = excess(5, "pi", 0, "early")
    report.numbers(
        r"bring the reweighted line {}\% below the random model towards the exact result",
        percent(-row["mean_excess"], row["error"]),
    )
    report.statement(
        "the other $5\\times5$ data show no clear contribution",
        max(
            abs(r["mean_excess"] / r["error"])
            for r in (excess(5, flux, U, "early") for flux, U in (("0", 0), ("0", 4), ("pi", 4), ("0", 8), ("pi", 8)))
        ),
        0,
        2,
    )
    worst = [excess(6, flux, U, "early") for flux in ("0", "pi") for U in (0, 4, 8)]
    report.numbers(
        "they cannot meet the constraints (missing some by {} to {})",
        min(r["largest_residual"] for r in worst),
        max(r["largest_residual"] for r in worst),
    )
    report.statement("for weights $w_x$, falls below 80", max(r["smallest_effective"] for r in worst), 0, 80)
    at_eight = [late[L, flux, 8] for L, flux in SETS]
    report.numbers(
        r"At $U=8$ the late-time deviation is {}--{}\%", percent(min(at_eight)), percent(max(at_eight))
    )
    report.numbers(
        r"Some published doublon densities are negative, down to ${}$ on $6\times6$ and ${}$ on $5\times5$ sites",
        *[smallest_doublon_density(L) for L in (6, 5)],
    )
    report.numbers(
        "the reweighted samples also miss some constraints by up to {},",
        max(excess(6, flux, 8)["largest_residual"] for flux in ("0", "pi")),
    )
    own = [deviation(random["all_neighbours"], exact["circuit"], L, flux, 0, LATE) for L, flux in SETS]
    state = [
        deviation(random["tensor_network"], tensor, L, flux, U, LATE)
        for L, flux in SETS
        for U in (0, 4, 8)
        if (L, flux, U) != (6, "pi", 8)
    ]
    report.numbers(
        r"reproduces the exact late-time line at $U=0$ to {}--{}\%, and one with those of the tensor-network state reproduces the published tensor-network line to {}--{}\%",
        *map(percent, (min(own), max(own), min(state), max(state))),
    )
    for block, name, values in tableS1.rows():
        report.table("tab:null", f"{block} | {name}", np.ravel(values))


def raw_excess():
    """Raw line against the random model with raw local values: mean over four data sets, and chi^2."""
    means, total, count = [], 0.0, 0
    for flux in ("0", "pi"):
        for U in (0, 4):
            rows = tables.read("raw_excess.csv", flux=flux, U=U)
            model, error = np.mean([r["random_line_sum"] for r in rows]), np.array([r["error"] for r in rows])
            difference = np.array([r["raw_line_sum"] - r["random_line_sum"] for r in rows])
            means.append((difference.mean() / model, (error @ error) ** 0.5 / len(rows) / model))
            total, count = total + ((difference / error) ** 2).sum(), count + len(rows)
    value, error = np.array(means).T
    return percent(value.mean(), (error @ error) ** 0.5 / len(error)), total, count


def smallest_doublon_density(L):
    N, on_site = L * L, 4 * L * (L - 1)
    values = np.array(
        [
            v
            for flux in ("0", "pi")
            for v in tables.local_values(f"local_values_{L}x{L}.csv", L, flux=flux, U=8, source="mitigated").values()
        ]
    )
    up, down, both = values[:, :N], values[:, N : 2 * N], values[:, 2 * N + on_site : 3 * N + on_site]
    return float(((1 - up - down + both) / 4).min())


def neighbour_correlation(flux, U):
    """Average <S^z S^z> of neighbours in the published two-body data on 6 x 6 sites for 1.0 <= t <= 1.2."""
    names, B = value_names(6), 2 * len(bonds(6))
    values = tables.local_values("local_values_6x6.csv", 6, flux=flux, U=U, source="mitigated")
    v = np.mean([values[flux, U, t] for t in LATEST], 0)
    equal, opposite = v[2 * 36 : 2 * 36 + B], v[-B:]
    assert names[-1].startswith("ZZ_d") and len(names) == len(v)
    return (equal.sum() - opposite.sum()) / 16 / len(bonds(6))


def published_corrections():
    """At U = 4: reweighted shots with all neighbour constraints over the published late-time lines, minus 1, in %."""
    ratio = []
    for L, flux in ((5, "0"), (6, "0"), (5, "pi"), (6, "pi")):
        value, error = late_sum_of_all(L, flux, 4)
        reference = summed(published, L, flux, 4, LATE)
        ratio.append(percent(value / reference - 1, error / reference))
    return ratio


def mitigated_constraints():
    """Late-time errors of the shots with published mitigated constraint values: without and with the opposite spins."""
    lines = [tables.lines("measured_lines.csv", series=f"{s}_mitigated") for s in ("paper", "all")]
    return {(L, flux): [deviation(x, exact["circuit"], L, flux, 0, LATE) for x in lines] for L, flux in SETS}


def exact_result(report):
    late = [deviation(exact["circuit"], exact["continuous"], L, flux, 0, LATE) for L, flux in SETS]
    report.statement(
        r"At late times the lines of the circuit and of continuous time agree within 5\%", percent(max(late)), 0, 5
    )
    noise = []
    for L, flux in SETS:
        difference = join(exact["circuit"], L, flux, 0, LATE) - join(exact["continuous"], L, flux, 0, LATE)
        errors = np.hypot(
            join(exact_error["circuit"], L, flux, 0, LATE), join(exact_error["continuous"], L, flux, 0, LATE)
        )
        noise.append(((difference**2).sum() / (errors**2).sum()) ** 0.5)
    report.statement("which is the size of the sampling noise", float(np.mean(noise)), 0.7, 1.4)

    def error(lines, series, L, flux, t):
        return deviation(lines, exact[series], L, flux, 0, (t,))

    cases = [(L, flux, t) for L, flux in SETS for t in ALL_TIMES]
    closer = [error(tensor, "continuous", *c) < error(published, "circuit", *c) for c in cases]
    both_continuous = sum(error(tensor, "continuous", *c) < error(published, "continuous", *c) for c in cases)
    others = [c for c, wins in zip(cases, closer, strict=True) if not wins]
    report.numbers(
        "The tensor network is closer than the published data in {} of the {} combinations of time, flux and size, and in {} when both",
        sum(closer),
        len(cases),
        both_continuous,
    )
    report.numbers(
        "That statement holds in the remaining {} cases, eight of which have flux and $t\\ge{}$",
        len(others),
        min(t for _, flux, t in others if flux == "pi" and t > 0.9),
    )
    report.statement(
        "eight of which have flux and $t\\ge0.95$", sum(flux == "pi" and t >= 0.95 for _, flux, t in others), 8, 8
    )
    worst = [
        deviation(x, exact[s], 6, "pi", 0, LATEST)
        for x, s in ((tensor, "continuous"), (published, "circuit"), (random["paper"], "circuit"))
    ]
    report.numbers(
        r"for $1.0\le t\le1.2$, the tensor network is off by {}\%, the published data by {}\% and the random bitstrings by {}\%",
        *map(percent, worst),
    )
    without, with_flux = (share_in_band(exact["circuit"], [(L, flux, 0) for L in (5, 6)], LATE) for flux in ("0", "pi"))
    report.statement(
        r"the exact line falls inside the published 68\% band at none of the points without flux",
        percent(without),
        0,
        0,
    )
    report.numbers(r"at none of the points without flux and at {}\% of them with flux", percent(with_flux))
    for (L, flux), values in tableS2.rows().items():
        report.table("tab:exact", rf"${L}\times{L}$, " + ("0" if flux == "0" else r"$\pi$"), np.ravel(values))
    residual = {}
    for r in tables.read("measured_lines.csv", size=6, U=0, series="all"):
        residual[r["time"]] = max(residual.get(r["time"], 0.0), r["largest_residual"])
    report.numbers(
        "the largest residual is {} at late times and rises to {} at $t=0.25$",
        max(residual[t] for t in LATE),
        residual[0.25],
    )

    with_paper, with_all, models = (
        {s: deviation(x, exact["circuit"], *s, 0, LATE) for s in SETS}
        for x in (measured["paper"], measured["all"], random["all_neighbours"])
    )
    report.numbers(
        r"giving {} without flux and {} with flux on $6\times6$ sites", with_paper[6, "0"], with_paper[6, "pi"]
    )
    report.numbers(
        "Adding the {} correlations between neighbours of opposite spin cuts these errors to {} and {} for the same samples, "
        r"and lowers the $5\times5$ errors from {} and {} to {} and {}",
        len(constrained_pairs(6, True)) - len(constrained_pairs(6)),
        with_all[6, "0"],
        with_all[6, "pi"],
        with_paper[5, "0"],
        with_paper[5, "pi"],
        with_all[5, "0"],
        with_all[5, "pi"],
    )
    report.numbers(
        r"({} and {} on $6\times6$, {} and {} on $5\times5$, Supplementary Table",
        models[6, "0"],
        models[6, "pi"],
        models[5, "0"],
        models[5, "pi"],
    )

    last = [flux_ratio(exact["circuit"], t) for t in (1.1, 1.15, 1.2)]
    seen = [flux_ratio(published, t) for t in LATEST]
    report.numbers(
        "the flux enhancement reaches a factor of {} at $t=0.85$, falls to {} at $t=1.0$ and disappears from $t=1.1$ on, "
        "where the factor is {} to {}",
        flux_ratio(exact["circuit"], 0.85),
        flux_ratio(exact["circuit"], 1.0),
        min(last),
        max(last),
    )
    report.statement(
        "the flux enhancement reaches a factor of 2.3 at $t=0.85$",
        max(LATE, key=lambda t: flux_ratio(exact["circuit"], t)),
        0.85,
        0.85,
    )
    report.numbers("In the published data, by contrast, the factor stays between {} and {} for", min(seen), max(seen))

    report.statement(
        "its line at $U=0$ exceeds the published one at $U=4$",
        summed(exact["circuit"], 6, "0", 0) / summed(published, 6, "0", 4),
        1,
        2,
    )
    gain = {
        (name, flux): summed(x, 6, flux, 4) / summed(published, 6, flux, 4)
        for name, x in (("raw", measured["all"]), ("random", random["all_neighbours"]))
        for flux in ("0", "pi")
    }
    report.statement(
        "both give more than twice the published line without flux", min(gain["raw", "0"], gain["random", "0"]), 2, 3
    )
    more = [gain[name, "pi"] - 1 for name in ("raw", "random")]
    report.numbers(r"without flux, and {}--{}\% more with flux", percent(min(more)), percent(max(more)))
    report.numbers(
        r"exceed the published line without flux by {}\% on $5\times5$ and by {}\% on $6\times6$ sites, and with flux by {}\% and {}\%",
        *published_corrections(),
    )
    tested = mitigated_constraints()
    report.numbers(
        r"halve the error of the line, from {} to {} on $5\times5$ and from {} to {} on $6\times6$ sites, "
        "whereas with flux they make little difference ({} to {} and {} to {})",
        *tested[5, "0"],
        *tested[6, "0"],
        *tested[5, "pi"],
        *tested[6, "pi"],
    )
    report.statement(
        "the average neighbour correlation in the published two-body data grows by half",
        neighbour_correlation("0", 8) / neighbour_correlation("0", 4),
        1.4,
        1.6,
    )
    report.numbers(
        r"The line of the random model with all neighbours changes by {}\%",
        percent(summed(random["all_neighbours"], 6, "0", 8) / summed(random["all_neighbours"], 6, "0", 4) - 1),
    )
    report.statement(
        "whereas that of the tensor network falls by a third",
        1 - summed(tensor, 6, "0", 8) / summed(tensor, 6, "0", 4),
        0.3,
        0.37,
    )
    for name, values in tableS3.rows():
        report.table("tab:sum", name, list(values.values()))
    error = [
        sum(
            r["line_sum_error"] ** 2
            for r in tables.read("exact_runs.csv", size=6, flux=f, series="circuit")
            if r["time"] in LATEST
        )
        ** 0.5
        / 5
        for f in ("0", "pi")
    ]
    report.numbers("Exact values have statistical errors of {}", max(error))
    fits = {
        f: [r for r in tables.read("measured_lines.csv", size=6, flux=f, U=4, series="all") if r["time"] in LATEST]
        for f in ("0", "pi")
    }
    report.numbers(
        "(largest residual {} without and {} with flux",
        *[max(r["largest_residual"] for r in fits[f]) for f in ("0", "pi")],
    )
    report.statement(
        "about 150 effective samples", float(np.mean([r["effective_shots"] for f in fits for r in fits[f]])), 130, 180
    )


def other_initial_states(report):
    """At U = 4 other arrangements of the holes and singlets, on 5 x 4 sites and all of them on 4 x 3 sites."""
    share = [tableS4.share(state, 4, flux, "line") for state in ("corners", "centre") for flux in FLUXES]
    report.numbers(
        r"In both cases, the random configurations give {}--{}\% of the exact line per sample",
        percent(min(share)),
        percent(max(share)),
    )
    drift = {state: [open_share(4, "pi", window=(t, t), state=state) for t in TIMES] for state in ("corners", "centre")}
    report.numbers(
        r"With flux the ratio again rises between $t=0.6$ and 1.2, "
        r"from {}\% to {}\% for the corners and {}\% to {}\% for the centre",
        *[percent(drift[state][k]) for state in ("corners", "centre") for k in (0, -1)],
    )
    report.statement(
        "With flux the ratio again rises between", min(np.diff(x).min() for x in drift.values()), 0, np.inf
    )
    growth = [growth_in_random(state, flux) for state in ("corners", "centre") for flux in FLUXES]
    report.numbers(
        r"Averaged over pairs, the random configurations contain {}--{}\% of the growth from distance 3 to 7",
        percent(min(growth)),
        percent(max(growth)),
    )
    parts = np.array([parts_of_the_excess(state, 4, flux) for state in tableS4.STATES for flux in FLUXES])
    report.numbers(
        r"The random configurations have a smaller line per pair, removing {}--{}\% of the sum, "
        r"and more pairs at large distances, adding {}--{}\%",
        *[percent(f(x)) for x in (-parts[:, 0], parts[:, 1]) for f in (min, max)],
    )
    found = {(U, flux): tableS4.all_arrangements(U, flux, "line") for U in (4, 8) for flux in FLUXES}
    report.numbers("we follow all {} arrangements of two holes", int(found[4, "0"][1].sum()))
    mean = {key: tableS4.mean_and_spread(*x) for key, x in found.items()}
    report.numbers(
        r"The random configurations give on average {}\% of the line without flux and {}\% with flux, "
        r"with a {}\% standard deviation across arrangements",
        percent(mean[4, "0"][0]),
        percent(mean[4, "pi"][0]),
        percent(mean[4, "0"][1]),
    )
    report.statement(r"with a 3\% standard deviation across arrangements", percent(mean[4, "pi"][1]), 2.5, 3.5)
    single = np.concatenate([found[4, flux][0] for flux in FLUXES])
    report.numbers(r"single arrangements ranging from {}\% to {}\%", percent(single.min()), percent(single.max()))
    report.numbers(
        r"at $U=8$, the average is {}\% without and {}\% with flux, with a standard deviation of {}\%",
        percent(mean[8, "0"][0]),
        percent(mean[8, "pi"][0]),
        percent(mean[8, "0"][1]),
    )
    report.statement(r"with a standard deviation of 6\%", percent(mean[8, "pi"][1]), 5.5, 6.5)


def contrast_row(series, M, size=4, U=0, window="0.3-0.5"):
    (row,) = tables.read("string_contrast.csv", size=size, U=U, window=window, series=series, distance=M)
    return row["value"], row["error"] or 0.0


def retained(L, M):
    raw, value = contrast_row("raw", M, L), contrast_row("exact", M, L)[0]
    return percent(raw[0] / value, abs(raw[1] / value))


FLUXES, WINDOW = ("0", "pi"), (0.6, 1.2)
TIMES = tuple(sorted({r["time"] for r in tables.read("open_lattice_lines.csv") if r["time"] >= WINDOW[0]}))


def open_share(U, flux, constraints="all_neighbours", window=WINDOW, state="main"):
    """Line of the random configurations over the exact line of the open 5 x 4 lattice, summed over distances."""
    return tableS4.share(state, U, flux, "line", constraints, window)


def ratio_by_distance(U, flux, column, state="main"):
    """Random over exact values of a column at the distances 3 to 7."""
    model, exact = (open_line(U, flux, column, c, state=state)[0] for c in ("all_neighbours", None))
    return model / exact


def parts_of_the_excess(state, U, flux):
    """What the line per pair and the number of pairs contribute to the excess of the random line per sample.

    The line per pair enters with the weights that the distances have in the exact line. The number of pairs makes up
    the rest.
    """
    line = open_line(U, flux, state=state)[0]
    per_pair = line / line.sum() @ (ratio_by_distance(U, flux, "per_pair", state) - 1)
    return per_pair, open_share(U, flux, state=state) - 1 - per_pair


EXACT_STATES = [
    (state, U, flux) for state in tableS4.STATES for U in ((0, 4, 8) if state == "main" else (0, 4)) for flux in FLUXES
]


def growth_with_distance(state, U, flux):
    """Exact line averaged over pairs at distance 7 over that at distance 3. The number of bonds grows by a factor of 5."""
    line = open_line(U, flux, "per_pair", state=state)[0]
    return line[-1] / line[0]


def growth_in_random(state, flux, U=4):
    """Share of the growth per pair from distance 3 to 7 that the random configurations contain."""
    exact, model = (open_line(U, flux, "per_pair", c, state=state)[0] for c in (None, "all_neighbours"))
    return (model[-1] - model[0]) / (exact[-1] - exact[0])


def flux_factor(t, U=4, state="main", constraints=None):
    """Line of the open 5 x 4 lattice with flux over the line without, summed over distances."""
    with_flux, without = (open_line(U, flux, "line", constraints, (t, t), state)[0].sum() for flux in ("pi", "0"))
    return with_flux / without


def interacting_states(report):
    report.numbers(r"we evolve the state vector of ${}\times10^{10}$ amplitudes", math.comb(20, 9) ** 2 / 1e10)
    steps = [max(small_systems.step_error_4x2(flux, U) for flux in FLUXES) for U in (4, 8)]
    report.numbers(
        r"its time step of 0.05 changes the line by at most {}\% at $U=4$ and {}\% at $U=8$", *map(percent, steps)
    )
    report.numbers(
        r"Summed over distances 3 to 7 per sample, the random configurations give {}\% of the exact line without and {}\% with flux",
        *[percent(open_share(4, flux)) for flux in FLUXES],
    )
    without, with_flux = ([open_share(4, flux, window=(t, t)) for t in TIMES] for flux in FLUXES)
    report.numbers(
        r"At single times the ratio stays within {}--{}\% without flux, "
        r"whereas with flux it rises steadily from {}\% at $t=0.6$ to {}\% at $t=1.2$",
        *map(percent, (min(without), max(without), with_flux[0], with_flux[-1])),
    )
    report.statement("whereas with flux it rises steadily", min(np.diff(with_flux)), 0, np.inf)
    report.numbers(
        r"At single distances it spans {}--{}\% and {}--{}\%",
        *[percent(f(ratio_by_distance(4, flux, "line"))) for flux in FLUXES for f in (min, max)],
    )
    exact_pairs, random_pairs = (
        [open_line(4, flux, "per_pair", c)[0] for flux in FLUXES] for c in (None, "all_neighbours")
    )
    report.numbers(
        "the exact line grows from ${}$ at distance 3 to ${}$ at distance 7 without flux and from ${}$ to ${}$ with flux",
        *[x[k] for x in exact_pairs for k in (0, -1)],
    )
    factors = {key: growth_with_distance(*key) for key in EXACT_STATES}
    report.numbers(
        "factors of {} and {} while the number of bonds rises fivefold",
        *[factors.pop(("main", 4, flux)) for flux in FLUXES],
    )
    report.numbers(
        "at $U=0$, 4 and 8, this factor lies between {} and {}", min(factors.values()), max(factors.values())
    )
    report.numbers(
        r"The random configurations contain {}\% and {}\% of this growth",
        *[percent(growth_in_random("main", flux)) for flux in FLUXES],
    )
    report.numbers(
        "across distances 3 to 7, where it is ${}$, ${}$, ${}$, ${}$ and ${}$ without flux "
        "and ${}$, ${}$, ${}$, ${}$ and ${}$ with flux",
        *(exact_pairs[0] - random_pairs[0]),
        *(exact_pairs[1] - random_pairs[1]),
    )
    rest = [(p - q)[-1] / (p - q)[0] for p, q in zip(exact_pairs, random_pairs, strict=True)]
    report.statement("The part they miss grows by less than a factor of two", max(rest), 1, 2)
    for name, values in tableS4.rows():
        report.table("tab:open", name, values)
    other_initial_states(report)
    report.numbers(
        r"At $U=0$ the random configurations give {}\% of the exact line without and {}\% with flux, "
        r"whereas at $U=8$ they reach {}\% and {}\%",
        *[percent(open_share(U, flux)) for U in (0, 8) for flux in FLUXES],
    )
    per_pair, pairs = (
        np.array([ratio_by_distance(8, flux, column) - 1 for flux in FLUXES]) for column in ("per_pair", "pairs")
    )
    report.numbers(
        r"a line per pair that is {}--{}\% too large at every distance "
        r"and from {}--{}\% more pairs at distances 5 to 7",
        *[percent(f(x)) for x in (per_pair, pairs[:, 2:]) for f in (np.min, np.max)],
    )
    for sentence, flux, share in (
        ("Those extra pairs cause half of the excess without flux", "0", 1 / 2),
        ("half of the excess without flux and two thirds with flux", "pi", 2 / 3),
    ):
        parts = parts_of_the_excess("main", 8, flux)
        report.statement(sentence, parts[1] / sum(parts), share - 0.05, share + 0.05)
    wide = [[open_share(U, flux, "all_pairs") for flux in FLUXES] for U in (0, 4, 8)]
    numbers = [
        open_line(U, flux, "pairs", "all_pairs")[0] / open_line(U, flux, "pairs")[0] - 1
        for U in (0, 4, 8)
        for flux in FLUXES
    ]
    report.statement(
        r"the correct number of holon--doublon pairs to within 2\% at every distance",
        percent(np.abs(numbers).max()),
        0,
        2,
    )
    report.numbers(
        r"For both fluxes they give {}--{}\% of the exact line at $U=0$, {}--{}\% at $U=4$ and {}\% at $U=8$",
        *[percent(f(x)) for x in wide[:2] for f in (min, max)],
        percent(wide[2][0]),
    )
    report.statement(r"and 115\% at $U=8$", percent(wide[2][1]), 114.5, 115.5)
    wide = [[tableS4.share("main", U, flux, "per_pair", "all_pairs") for flux in FLUXES] for U in (0, 4, 8)]
    report.numbers(
        r"or {}--{}\%, {}--{}\% and {}--{}\% when averaged over pairs",
        *[percent(f(x)) for x in wide for f in (min, max)],
    )
    report.statement(
        "At $U=8$ the line is further from the exact one even though the number of pairs is right",
        min(open_share(8, flux, "all_pairs") - open_share(8, flux) for flux in FLUXES),
        0.01,
        np.inf,
    )
    report.numbers(
        r"they give {}\% of the exact line without and {}\% with flux at $U=4$, and {}\% and {}\% at $U=0$",
        *[percent(open_share(U, flux, "paper")) for U in (4, 0) for flux in FLUXES],
    )
    report.numbers(
        r"Adding the missing constraint at $U=4$ raises their line by {}\% and {}\%",
        *[percent(open_share(4, flux) / open_share(4, flux, "paper") - 1) for flux in FLUXES],
    )
    report.numbers(
        r"exceed the published lines by {}\% on $5\times5$ and {}\% on $6\times6$ sites without flux, and by {}\% and {}\% with flux",
        *published_corrections(),
    )

    report.numbers(
        "the line with flux is {}, {}, {} and {} times that without flux at $t=0.6$, 0.7, 0.8 and 0.9, "
        "and {}, {} and {} times at $t=1.0$, 1.1 and 1.2",
        *[flux_factor(t) for t in TIMES],
    )

    def factors(lines, L):
        values = [summed(lines, L, "pi", 4, (t,)) / summed(lines, L, "0", 4, (t,)) for t in LATEST]
        return min(values), max(values)

    for sentence, lines in (
        (r"this factor is still {}--{} on $5\times5$ and {}--{} on $6\times6$ sites for", published),
        ("random configurations with the same constraints give {}--{} and {}--{}", random["paper"]),
        ("With all neighbour correlations the random model gives {}--{} and {}--{}", random["all_neighbours"]),
        ("and the tensor network gives {}--{} and {}--{}", tensor),
    ):
        report.numbers(sentence, *factors(lines, 5), *factors(lines, 6))
    extra = [
        np.mean([summed(x, L, "pi", 4, (t,)) / summed(x, L, "0", 4, (t,)) - 1 for t in LATEST])
        for x in (random["all_neighbours"], published)
        for L in (5, 6)
    ]
    report.statement(
        r"The constraint on neighbours of opposite spin thus removes most of the late enhancement of the random model on $6\times6$ sites",
        1 - extra[1] / extra[3],
        0.5,
        1,
    )
    raised = {
        L: [
            summed(random["paper"], L, "pi", 4, (t,))
            / summed(random["paper"], L, "0", 4, (t,))
            / summed(random["all_neighbours"], L, "pi", 4, (t,))
            * summed(random["all_neighbours"], L, "0", 4, (t,))
            - 1
            for t in LATEST
        ]
        for L in (5, 6)
    }
    small = [
        flux_factor(t, state=state, constraints="paper") / flux_factor(t, state=state, constraints="all_neighbours") - 1
        for state in tableS4.STATES
        for t in TIMES[-3:]
    ]
    report.numbers(
        r"raises the factor by only {}--{}\%, compared with {}--{}\% on $6\times6$ and {}--{}\% on $5\times5$ sites",
        *[percent(f(x)) for x in (small, raised[6], raised[5]) for f in (min, max)],
    )
    late = [flux_factor(t, state=state) for state in ("corners", "centre") for t in TIMES[-3:]]
    report.numbers(
        "for the two other initial states the factor is {} to {} at the last three times", min(late), max(late)
    )
    report.numbers(
        "At $U=8$ the exact factor falls from {} at $t=0.6$ to {} at $t=0.9$ and rises again to {} at $t=1.2$",
        *[flux_factor(t, 8) for t in (0.6, 0.9, 1.2)],
    )

    number = {
        (U, flux): open_line(U, flux, "pairs")[0] / open_line(U, flux, "pairs", "all_neighbours")[0]
        for U in (0, 4, 8)
        for flux in FLUXES
    }
    report.numbers(
        "between distances 3 and 7 this ratio falls from {} to {} at $U=4$ and from {} to {} at $U=8$, "
        "yet it also falls from {} to {} at $U=0$, where the electrons do not interact. "
        "With flux, the ratios at distance 7 are {}, {} and {} at $U=0$, 4 and 8",
        *[number[U, "0"][k] for U in (4, 8, 0) for k in (0, -1)],
        *[number[U, "pi"][-1] for U in (0, 4, 8)],
    )


def neel_line(series, window="0.3-0.5", U=0):
    return np.array([r["value"] for r in tables.read("neel_lines.csv", size=4, U=U, window=window, series=series)])


def neel_ratios(U):
    """Random over exact line for the Neel state on 4 x 4 sites, summed over distances, in three windows of time."""
    windows = "0.3-0.5", "0.6-0.8", "1.0-1.2"
    return [neel_line("random_all_neighbours", w, U).sum() / neel_line("circuit", w, U).sum() for w in windows]


def string_contrast(report):
    lines = [neel_line(s) for s in ("circuit", "mitigated", "random_paper")]
    report.statement(
        "because all three nearly coincide", percent(max(np.abs(x / lines[0] - 1).max() for x in lines[1:])), 0, 20
    )
    report.numbers(
        "At distance 2 it is ${}$ in the exact circuit, ${}$ in the mitigated data and ${}$ in the random model",
        *[contrast_row(s, 2) for s in ("circuit", "mitigated", "random_paper")],
    )
    report.numbers(
        r"the raw samples retain {}\% of it on $4\times4$ sites, {}\% on $5\times5$ and {}\% on $6\times6$ at $M=2$",
        *[retained(L, 2) for L in (4, 5, 6)],
    )
    report.numbers(r"at $M=2$, and {}\%, {}\% and {}\% at $M=3$", *[retained(L, 3) for L in (4, 5, 6)])
    for sentence in (
        "give at most 0.001 in magnitude at $M=2$",
        "Random models with the raw densities and neighbour correlations give almost none",
    ):
        report.statement(sentence, max(abs(contrast_row("random_raw", 2, L)[0]) for L in (4, 5, 6)), 0, 0.00105)
    report.numbers(
        r"gives ${}$ of the raw ${}$ on $4\times4$ sites and ${}$ of ${}$ on $5\times5$",
        *[contrast_row(s, 2, L) for L in (4, 5) for s in ("random_all_pairs", "raw")],
    )
    apart = []
    for L in (4, 5, 6):
        raw, model = contrast_row("raw", 2, L), contrast_row("random_raw", 2, L)
        apart.append(abs(raw[0] - model[0]) / np.hypot(raw[1], model[1]))
    report.numbers(
        r"differ from the random model by {}, {} and {} standard errors on $4\times4$, $5\times5$ and $6\times6$ sites", *apart
    )
    report.statement("clearly on 16 and 25 sites and less clearly on 36 sites", min(apart[:2]) / apart[2], 2, np.inf)
    report.numbers(
        "the raw samples give ${}$, more than the exact ${}$",
        contrast_row("raw", 2, window="0.6-0.8"),
        contrast_row("exact", 2, window="0.6-0.8")[0],
    )
    for sentence, series in (
        ("the exact three-step circuit of the experiment gives ${}$, ${}$ and ${}$ at", "circuit"),
        ("small time steps give ${}$, ${}$ and ${}$", "small_steps"),
        ("The mitigated samples give ${}$, ${}$ and ${}$", "mitigated"),
        ("and the random model ${}$, ${}$ and ${}$", "random_paper"),
    ):
        report.numbers(sentence, *[contrast_row(series, M, U=8, window="0.6-0.8") for M in (2, 3, 4)])
    limits = [f(neel_ratios(U)) for U in (0, 4, 8) for f in (min, max)]
    report.numbers(
        "gives {} to {} times the exact line summed over distances at $U=0$, {} to {} times at $U=4$ and {} to {} times at $U=8$",
        *limits,
    )
    (row,) = tables.read("bonds_on_path.csv", U=8, window="0.6-0.8", distance=3)
    report.numbers(
        "a bond on the path at $M=3$ carries ${}$, whereas the same bonds carry ${}$ away from the path",
        row["on_path"],
        row["away_from_path"],
    )


def trapped_ions(report):
    distances = (3, 4, 5)
    device, network = (
        {(U, M): ion_line(U, s, M) for U in (0, 4) for M in distances} for s in ("device", "tensor_network")
    )
    circuit, continuous = ([ion_line(0, f"exact_{s}", M) for M in distances] for s in ("circuit", "continuous"))
    report.numbers(
        "exact sampling on 28 sites for the four Trotter steps of the experiment gives ${}$, ${}$ and ${}$ at distances 3, 4 and 5",
        *circuit,
    )
    report.numbers("in agreement with ${}$, ${}$ and ${}$ from the device", *[device[0, M] for M in distances])
    report.statement(
        "in agreement with",
        max(
            abs(device[0, M][0] - c[0]) / math.hypot(device[0, M][1], c[1])
            for M, c in zip(distances, circuit, strict=True)
        ),
        0,
        2,
    )
    sentence = "three to five times the exact line in continuous time"
    report.numbers(
        f"the tensor network gives ${{}}$, ${{}}$ and ${{}}$, {sentence}", *[network[0, M][0] for M in distances]
    )
    ratios = [network[0, M][0] / c[0] for M, c in zip(distances, continuous, strict=True)]
    report.statement(sentence, min(ratios), 2.5, 3.5)
    report.statement(sentence, max(ratios), 4.5, 5.5)
    pooled = [cluster_line_with_pair(4, c, 3)[0] for c in CLUSTERS]
    report.numbers(
        "on 20-site clusters of four shapes give ${}$ to ${}$ (averaged over the samples that contain a pair, because the "
        "clusters are small), compared with ${}$ from the device and ${}$ from the tensor network",
        max(pooled),
        min(pooled),
        device[4, 3],
        network[4, 3][0],
    )
    number_of_doublons(report)
    shuffled_samples(report, device, network)
    local_averages(report)
    pairs_and_charges(report)
    closed_loops(report)


def number_of_doublons(report):
    """Averages over 1 <= t <= 2. Clusters and tori are scaled to 28 sites, with one initial pair per 28 sites."""
    late = [r for r in tables.read("trapped_ion_doublons.csv") if r["time"] >= LATE_IONS[0]]

    def released(U, series, *columns):
        """Average over the times and the columns, for example over doublons and holons."""
        return float(np.mean([r[c] for r in late if r["U"] == U and r["series"] == series for c in columns]))

    def mitigated(U):
        """The published curve and its error, which the release takes as the same for all times and both columns."""
        return tuple(released(U, "mitigated", f"doublons{end}", f"holons{end}") for end in ("", "_error"))

    def on_28_sites(rows, n_sites, number):
        """{(U, shape): {time: number of doublons}} from the runs with and without the initial pair."""
        found = {}
        for r in rows:
            if r["time"] >= LATE_IONS[0]:
                share = n_sites / 28 if r["initial_pair"] else 1 - n_sites / 28
                by_time = found.setdefault((r["U"], r["shape"]), {})
                by_time[r["time"]] = by_time.get(r["time"], 0) + 28 / n_sites * share * number(r)
        return found

    def average(by_time):
        return float(np.mean(list(by_time.values())))

    def growth(by_time):
        return by_time[2.0] / by_time[1.6] - 1

    def doublons(row, Lx):
        """Number of doublons from the local values of a lattice with Lx x 4 sites."""
        sites = [f"{x}{y}" for x in range(Lx) for y in range(4)]
        return sum(1 - row[f"Z_u{s}"] - row[f"Z_d{s}"] + row[f"ZZ_ud_{s}"] for s in sites) / 4

    clusters = on_28_sites(tables.read("local_values_clusters.csv"), 20, lambda r: doublons(r, 5))
    at_zero, at_four = ([by_time for (U, _), by_time in clusters.items() if U == u] for u in (0, 4))
    trotter = tables.read("trotter_doublons.csv", U=4)
    (circuit, large), (continuous, large_continuous) = (
        (
            on_28_sites([r for r in trotter if r["shape"] != "5x4"], 12, lambda r, c=c: r[c]),
            on_28_sites([r for r in trotter if r["shape"] == "5x4"], 20, lambda r, c=c: r[c])[4, "5x4"],
        )
        for c in ("circuit", "continuous")
    )
    majorana = {r["time"]: r["doublons"] for r in late if (r["U"], r["series"]) == (4, "majorana_propagation")}

    report.numbers(
        "On 28 sites, the data give {} doublons (mean of doublons and holons, as in ref.~\\citenum{Alam56}, "
        "with the released error taken as common to all times), "
        r"{}\% above the {} from Majorana propagation, an approximate classical simulation of the same circuit",
        mitigated(4),
        percent(mitigated(4)[0] / average(majorana) - 1),
        average(majorana),
    )
    torus = Torus(7, 4, doublon=(3, 2))
    exact = [torus.exact_averages(torus.experiment_circuit(t)) for t in majorana]
    exact_circuit = float(np.mean([doublons(dict(zip(torus.value_names(), v)), 7) for v in exact]))
    sentence = "At $U=0$, the data give {} doublons, agreeing with {} for the exact circuit"
    report.numbers(sentence, mitigated(0), exact_circuit)
    difference = abs(mitigated(0)[0] - exact_circuit) / mitigated(0)[1]
    report.statement("agreeing with 6.21 for the exact circuit", difference, 0, 2)
    deficit = [1 - average(x) / released(0, "exact_continuous", "doublons") for x in at_zero]
    report.numbers(
        r"the exact clusters scaled to 28 sites give {} to {} doublons (a scaling that gives {}--{}\% too few at $U=0$), "
        "and the tensor network gives {}",
        *[f([average(x) for x in at_four]) for f in (min, max)],
        percent(min(deficit)),
        percent(max(deficit)),
        released(4, "tensor_network", "doublons"),
    )
    # The samples of local_values_clusters.csv have the time step 0.1, trotter_doublons.csv is extrapolated to zero
    raised = []
    for pair in (1, 0):
        rows = tables.read("local_values_clusters.csv", U=4, shape="5x4", initial_pair=pair)
        sampled = {r["time"]: doublons(r, 5) for r in rows if r["time"] >= LATE_IONS[0]}
        exact = {r["time"]: r["continuous"] for r in trotter if (r["shape"], r["initial_pair"]) == ("5x4", pair)}
        raised.append(percent(average(sampled) / average(exact) - 1))
    report.numbers(
        r"On the $5\times4$ cluster and averaged over $1\le t\le2$, it raises the number of doublons by {}\% with and {}\% "
        "without the initial pair",
        *raised,
    )
    lower = sorted(1 - average(circuit[key]) / average(continuous[key]) for key in circuit)
    report.numbers(
        r"the exact circuit has {}\% fewer doublons than continuous time and, scaled to 28 sites, agrees with Majorana "
        "propagation within {} at every time",
        percent(1 - average(large) / average(large_continuous)),
        max(abs(large[t] - majorana[t]) for t in majorana),
    )
    report.numbers(r"these steps lower the number by {}--{}\%", *map(percent, lower))
    report.numbers(
        r"From $t=1.6$ to 2.0, the number grows by {}\% in Majorana propagation, {}\% in the exact circuit on the "
        r"cluster and {}--{}\% on the tori, compared with at most {}\% on the tori",
        percent(growth(majorana)),
        percent(growth(large)),
        *[percent(f(map(growth, circuit.values()))) for f in (min, max)],
        percent(max(map(growth, continuous.values()))),
    )
    report.statement("less than 1\\% on the clusters", max(map(growth, at_four)), 0, 0.01)


def shuffled_samples(report, device, network):
    def window(U, source, first, selection="all"):
        """Rows at distances 3, 4 and 5 of one window of time."""
        return tables.read("trapped_ion_shuffled.csv", U=U, source=source, selection=selection, first_time=first)

    late = window(4, "device", 1)
    report.numbers(
        "the released averages of the measured bitstrings are ${}$, ${}$ and ${}$ at distances 3, 4 and 5, "
        r"compared with ${}$, ${}$ and ${}$ for the shuffled bitstrings",
        *[device[4, r["distance"]] for r in late],
        *[r["shuffled"] for r in late],
    )
    report.numbers(r"($\chi^2={}$ for three degrees of freedom", late[0]["chi2"])
    report.numbers(
        r"where it gives $\chi^2={}$ for $t\le0.3$ and $\chi^2={}$ for $0.4\le t\le0.9$",
        window(4, "device", 0.1)[0]["chi2"],
        window(4, "device", 0.4)[0]["chi2"],
    )
    away = [(r["shuffled"] - network[4, r["distance"]][0]) / r["difference_error"] for r in late]
    report.statement("by more than five standard errors at every distance", min(away), 5, 10)
    exact_line, free = window(0, "exact_circuit", 1), window(0, "device", 1)
    smaller = [1 - r["value"] / r["shuffled"] for r in exact_line]
    report.numbers(
        r"the exact line is {}\% to {}\% smaller than its own shuffled version, yet the {} measured bitstrings from these "
        r"times give only $\chi^2={}$",
        percent(min(smaller)),
        percent(max(smaller)),
        free[0]["units"],
        free[0]["chi2"],
    )
    report.statement(
        "A smaller measured line at $U=0$ than at $U=4$",
        max(device[0, r["distance"]][0] / device[4, r["distance"]][0] for r in late),
        0,
        1,
    )
    right, free = window(4, "device", 1, "right_numbers"), window(0, "device", 1, "right_numbers")
    report.numbers(r"{}\% of the bitstrings at $U=4$ no longer", percent(1 - right[0]["units"] / late[0]["units"]))
    report.numbers(
        "The {} bitstrings with the right numbers give ${}$, ${}$ and ${}$, compared with ${}$, ${}$ and ${}$ after shuffling "
        r"($\chi^2={}$, $p={}$)",
        right[0]["units"],
        *[(r["value"], r["value_error"]) for r in right],
        *[r["shuffled"] for r in right],
        right[0]["chi2"],
        float(chi2.sf(right[0]["chi2"], 3)),
    )
    report.numbers(r"the same selection of {} bitstrings gives $\chi^2={}$", free[0]["units"], free[0]["chi2"])
    smaller = [
        1 - cluster_line(4, c, M)[0] / cluster_line(4, c, M, "shuffled")[0]
        for M, clusters in ((3, CLUSTERS), (4, LARGER))
        for c in clusters
    ]
    report.numbers(
        r"are {}\% to {}\% smaller than those of their own shuffled samples",
        percent(min(smaller)),
        percent(max(smaller)),
    )


LATE_IONS, EARLIER_IONS = (1, 2), (0.6, 1.2)


def line_and_random(
    U, distance, window=LATE_IONS, clusters=CLUSTERS, constraints="all_neighbours", line_of=cluster_line
):
    """Exact lines of the clusters and the lines of random configurations with the same local averages."""
    return np.array(
        [[line_of(U, c, distance, window=window, constraints=k)[0] for k in (None, constraints)] for c in clusters]
    ).T


def growth_with_pair(window, U=4):
    """Exact line at distance 4 over that at distance 3, and the same for the part beyond local averages.

    Both are averages over the samples that contain a pair.
    """
    near, far = (line_and_random(U, M, window, LARGER, line_of=cluster_line_with_pair) for M in (3, 4))
    return far[0] / near[0], (far[0] - far[1]) / (near[0] - near[1])


def rests_with_pair(distance, window, U=4):
    """Part of the line beyond local averages on each cluster, and its error.

    The average is over the samples that contain a pair.
    """
    parts = np.array(
        [
            [cluster_line_with_pair(U, c, distance, window=window, constraints=k) for k in (None, "all_neighbours")]
            for c in LARGER
        ]
    )
    return parts[:, 0, 0] - parts[:, 1, 0], np.hypot(*parts[:, :, 1].T)


def rest_with_pair(distance, t):
    """The same at one time, averaged over the clusters."""
    rest, error = rests_with_pair(distance, (t, t))
    return float(np.mean(rest)), float(np.linalg.norm(error)) / len(LARGER)


def quotient(above, below):
    """Quotient of two independent values with errors, and its error. Works on arrays."""
    (a, a_error), (b, b_error) = above, below
    return a / b, abs(a / b) * np.hypot(a_error / a, b_error / b)


def rest_per_pair(state, flux, U=4):
    """Exact minus random line per pair on the open lattice, at the distances 3 to 7."""
    exact, model = (open_line(U, flux, "per_pair", c, state=state)[0] for c in (None, "all_neighbours"))
    return exact - model


def growth_over_bonds():
    """Largest growth of an exact late-time line at U = 4, in units of the growth of the number of bonds."""
    return max(
        *[growth_with_distance(state, 4, flux) / 5 for state in tableS4.STATES for flux in FLUXES],
        *growth_with_pair(LATE_IONS)[0] / 2,
    )


def shares_of_growth(window, U=4):
    """Growth of the random line from distance 3 to 4 over that of the exact line, for every cluster with both."""
    near, far = (line_and_random(U, M, window, LARGER) for M in (3, 4))
    return (far[1] - near[1]) / (far[0] - near[0])


def local_average_shares():
    """At U = 4 and t >= 1: random over exact lines, and the share of the growth from distance 3 to 4."""
    lines = np.concatenate([line_and_random(4, 3), line_and_random(4, 4, clusters=LARGER)], 1)
    return lines[1] / lines[0], shares_of_growth(LATE_IONS)


def local_averages(report):
    (late,) = tables.read(
        "trapped_ion_shuffled.csv", U=4, source="device", selection="all", first_time=1, last_time=2, distance=3
    )
    times = [r for r in tables.read("trapped_ion_lines.csv", U=4, series="device", distance=3) if r["time"] >= 1]
    report.numbers("{} bitstrings per time do not fix the local averages", late["units"] / len(times))
    free = np.concatenate([line_and_random(0, 3), line_and_random(0, 4, clusters=LARGER)], 1)
    report.numbers(
        r"the remainder by a factor of 1.6. At $U=0$ the random configurations give {}--{}\% of the exact line",
        *[percent(f(free[1] / free[0])) for f in (min, max)],
    )
    near, far = line_and_random(4, 3), line_and_random(4, 4, clusters=LARGER)
    share = [x[1] / x[0] for x in (near, far)]
    report.numbers(
        r"random configurations at $U=4$ give {}--{}\% of the exact line at distance 3 and {}--{}\% at distance 4",
        *[percent(f(x)) for x in share for f in (min, max)],
    )
    for block, line_of in tableS5.BLOCKS.items():
        for name, values in tableS5.rows(line_of):
            report.table("tab:ions", f"{block} | {name}", values)
    report.numbers(
        r"the time step of 0.1 changes the line by at most {}\%",
        percent(max(max(abs(small_systems.step_error_3x4(with_pair)[0])) for with_pair in (True, False))),
    )
    shares = [[cluster_line(4, c, M, "samples_with_pair")[0] for c in LARGER] for M in (3, 4)]
    report.numbers(
        "the share of samples with a pair falls from {}--{} at distance 3 to {}--{} at distance 4",
        *[f(x) for x in shares for f in (min, max)],
    )
    (line, rest), early = growth_with_pair(LATE_IONS), growth_with_pair(EARLIER_IONS)
    for f in (min, max):
        report.numbers(
            "the exact line grows by a factor of {}, like the number of bonds, and the remainder by a factor of {}",
            f(line),
            f(rest),
        )
    report.numbers(
        "the exact line grows by factors of {} to {} and the remainder by {} to {}, both faster than the number of bonds",
        *[f(x) for x in early for f in (min, max)],
    )
    free_lines = np.concatenate([growth_with_pair(window, U=0)[0] for window in (LATE_IONS, EARLIER_IONS)])
    free_rest = quotient(*[rests_with_pair(M, EARLIER_IONS, U=0) for M in (4, 3)])
    report.numbers(
        r"At $U=0$, the exact line still grows by factors of {} to {} on these clusters, whereas for $0.6\le t\le1.2$ "
        "the remainder does not. At distance 4, it is {} to {} times that at distance 3, with errors of {} to {}",
        *[f(x) for x in (free_lines, *free_rest) for f in (min, max)],
    )
    rests = {(state, flux): rest_per_pair(state, flux) for state in tableS4.STATES for flux in FLUXES}
    small = rests.pop(("corners", "0"))
    factors = [rest[-1] / rest[0] for rest in rests.values()]
    report.numbers(
        "the remainder per pair at distance 7 is {} to {} times that at distance 3", min(factors), max(factors)
    )
    report.statement("and stays below 0.0008 at all distances", max(abs(small)), 0, 0.0008)
    error = np.hypot(*[open_line(4, "0", "per_pair", c, state="corners")[1][0] for c in (None, "all_neighbours")])
    report.statement("the remainder at distance 3 is zero within its error", abs(small[0]) / error, 0, 1.1)
    times = [r["time"] for r in tables.read("cluster_lines.csv", U=4, shape=LARGER[0], distance=3, initial_pair=1)]
    times = [t for t in times if t >= 0.6]
    (three, error_3), (four, error_4) = (np.array([rest_with_pair(M, t) for t in times]).T for M in (3, 4))
    factor = dict(zip(times, zip(*quotient((four, error_4), (three, error_3)))))
    report.statement("It builds up first at distance 4", four[1] / min(four) - three[1] / min(three), 0.3, 1)
    sentence = "at distance 3 it changes sign between $t=0.6$ and 0.7 before growing until $t=1.2$"
    report.statement(sentence, float(three[0] > 0 > three[1]), 1, 1)
    report.statement(sentence, max(np.diff(three[times.index(0.7) : times.index(1.2) + 1])), -1, 0)
    report.statement(sentence, three[times.index(1.2)] / np.mean(three[times.index(1.2) + 1 :]), 0.9, 1.1)
    later = [factor[t][0] for t in times if t > 1]
    report.numbers(
        "falls from {} at $t=0.7$ to {} at $t=1.0$ and then stays between {} and {}",
        factor[0.7],
        factor[1.0],
        min(later),
        max(later),
    )
    near = line_and_random(4, 3, clusters=LARGER)
    growth = near - far
    report.statement("it grows by at most 0.0003 from distance 3 to 4", max(growth[0] - growth[1]), 0, 0.0003)
    late = shares_of_growth(LATE_IONS)
    report.numbers(
        r"whereas the line grows by {} to {}, so {}--{}\% of the growth lies in the random configurations",
        min(growth[0]),
        max(growth[0]),
        percent(min(late)),
        percent(max(late)),
    )
    lines = [line_and_random(4, M, clusters=c, constraints="paper") for M, c in ((3, CLUSTERS), (4, LARGER))]
    larger = [x[1] / x[0] - 1 for x in lines]
    report.numbers(
        r"the random line at $U=4$ is {}--{}\% larger than the exact one for $t\ge1$",
        percent(min(map(min, larger))),
        percent(max(map(max, larger))),
    )


def pairs_and_charges(report):
    """The trapped-ion state against the open lattices, and Supplementary Table 6."""
    window = (1, 1.2)
    clusters = np.concatenate([line_and_random(4, 3, window), line_and_random(4, 4, window, LARGER)], 1)
    lattice = np.array(
        [
            [open_line(4, f, constraints=c, window=window, state=s)[0][:2] for s in tableS4.STATES for f in FLUXES]
            for c in (None, "all_neighbours")
        ]
    )
    report.numbers(
        r"give {}--{}\% of the exact line for the three states on the open $5\times4$ lattice, compared with {}--{}\% for the trapped-ion state",
        *[percent(f(x[1] / x[0])) for x in (lattice, clusters) for f in (np.min, np.max)],
    )
    numbers = {}
    for U, name, values in tableS6.rows():
        report.table("tab:pairs", f"$U={U}$ | {name}", values)
        numbers.setdefault((U, name.split(",")[0]), []).append(values)
    singlets, triplets, free = (np.array(numbers[key]) for key in ((4, "singlets"), (4, "triplets"), (0, "triplets")))
    mean_lines = [f(x) for x in (singlets[:, :2], triplets[:, 0]) for f in (np.min, np.max)] + [triplets[:, 1].mean()]
    report.numbers(
        r"give {}--{}\% of the mean line for singlets with either kind of charge, whereas for triplets they give {}--{}\% "
        r"without flux and {}\% with flux. The rms difference between the two lines rises from {}--{}\% of the mean line "
        r"for singlets to {}--{}\% for triplets",
        *mean_lines,
        *[f(x[:, 2:]) for x in (singlets, triplets) for f in (np.min, np.max)],
    )
    smaller = []
    for charges, flux in itertools.product(("two_holes", "holon_doublon"), FLUXES):
        weights, singlet, _ = tableS6.lines(4, flux, "singlets", charges)
        smaller.append(weights @ singlet / (weights @ tableS6.lines(4, flux, "triplets", charges)[1]))
    report.numbers("the lines for triplets are {} to {} times smaller", min(smaller), max(smaller))
    report.statement("With flux the shortfall for triplets requires the interaction", free[:, 1].min(), 100, 115)
    report.statement("a holon and a doublon among triplets show this shortfall already at $U=0$", free[1, 0], 90, 95)
    early = {
        state: np.array([tableS6.ratio_and_difference(4, flux, state, (0.6, 0.8)) for flux in FLUXES])
        for state in tableS6.STATES
    }
    of_singlets, of_triplets = (np.array([v for state, v in early.items() if state[0] == p]) for p in tableS6.PAIRS)
    with_flux = [v[1, 0] for v in early.values()]
    report.numbers(
        r"for $t=0.6$ and 0.8 together, the triplets give {}--{}\% without flux, whereas with flux both kinds of pairs give "
        r"{}--{}\%. The rms difference is also larger for triplets at these times, at {}--{}\% against {}--{}\%",
        of_triplets[:, 0, 0].min(),
        of_triplets[:, 0, 0].max(),
        min(with_flux),
        max(with_flux),
        *[f(x[:, :, 1]) for x in (of_triplets, of_singlets) for f in (np.min, np.max)],
    )
    runs = [percent(f(cluster_runs(pair, window))) for pair in (1, 0) for f in (min, max)]
    report.numbers(r"The 20-site runs give {}--{}\% with the initial pair and {}--{}\% without it", *runs)

    def ends(U, initial_pair, *kinds):
        ratios = [percent(ratio) for pairs in kinds for ratio in small_tori(pairs, U, initial_pair)]
        return min(ratios), max(ratios)

    report.numbers(
        r"random configurations at $U=4$ give {}--{}\% of the line for a holon and a doublon among triplets and {}--{}\% among "
        r"singlets, against {}--{}\% for both at $U=0$. Without initial charges they give {}--{}\% for triplets and {}--{}\% for "
        r"singlets at $U=4$, and {}--{}\% and {}--{}\% at $U=0$",
        *ends(4, 1, "triplets"),
        *ends(4, 1, "singlets"),
        *ends(0, 1, "triplets", "singlets"),
        *[end for U in (4, 0) for pairs in ("triplets", "singlets") for end in ends(U, 0, pairs)],
    )
    late = {
        "triplets": [*percent(clusters[1] / clusters[0]), *triplets[:, :2].flat, *runs],
        "singlets": [*percent(lattice[1] / lattice[0]).flat, *singlets[:, :2].flat],
    }
    for pairs, ratios in late.items():
        ratios += [*ends(4, 1, pairs), *ends(4, 0, pairs)]
    report.numbers(
        r"is thus {}--{}\% too small for triplets in all these cases and {}--{}\% of the exact one for singlets",
        100 - max(late["triplets"]),
        100 - min(late["triplets"]),
        min(late["singlets"]),
        max(late["singlets"]),
    )


def cluster_runs(initial_pair, window, U=4):
    """Random over exact line of the 20-site runs with or without the initial pair, for every shape and distance."""
    lines = {}
    for k, name in enumerate(("cluster_random.csv", "cluster_lines.csv")):
        conditions = dict(constraints="all_neighbours") if k == 0 else {}
        for r in tables.read(name, U=U, initial_pair=initial_pair, **conditions):
            if window[0] <= r["time"] <= window[1]:
                lines.setdefault((r["shape"], r["distance"]), np.zeros(2))[k] += r["line"]
    return [random / exact for random, exact in lines.values()]


def small_tori(pairs, U, initial_pair, first_time=1, last_time=2):
    """Random over exact line on every 3 x 4 torus."""
    lines = {}
    for r in tables.read("small_tori.csv", pairs=pairs, U=U, initial_pair=initial_pair):
        if first_time <= r["time"] <= last_time:
            total = lines.setdefault(r["shape"], np.zeros(2))
            total += [r["random_line"], r["exact_line"]]
    return [random / exact for random, exact in lines.values()]


def closed_loops(report):
    def rows(U, source="device", selection="all"):
        return tables.read("trapped_ion_loops.csv", U=U, source=source, selection=selection, first_time=1)

    everything = rows(4)
    loops, areas = ([r for r in everything if r[k] == v] for k, v in (("area", 10), ("perimeter", 16)))
    assert [r["perimeter"] for r in loops] == [14, 16, 18, 20, 22] and [r["area"] for r in areas] == list(range(7, 16))
    five = "{}, {}, {}, {} and {}"
    report.numbers(
        f"the released raw loops are {five} for perimeters 14, 16, 18, 20 and 22, against {five} for the shuffled bitstrings",
        *[r[column] for column in ("published", "shuffled") for r in loops],
    )
    lower, errors = [1 - r["published"] / r["shuffled"] for r in loops], [deviation_in_errors(r) for r in loops]
    report.numbers(
        r"with measured values {}\% to {}\% lower ({} to {} standard errors) and a largest deviation of {} standard errors "
        "over all {} released shapes",
        percent(min(lower)),
        percent(max(lower)),
        min(errors),
        max(errors),
        max(map(deviation_in_errors, everything)),
        len(everything),
    )
    report.statement("the raw loops of the shuffled bitstrings decay almost like the measured ones", max(lower), 0, 0.2)
    right = rows(4, selection="right_numbers")
    lower = [1 - r["value"] / r["shuffled"] for r in right]
    report.numbers(
        r"In bitstrings with the right numbers the loops lie {}\% to {}\% lower (up to {} standard errors)",
        percent(min(lower)),
        percent(max(lower)),
        max(map(deviation_in_errors, right)),
    )
    clusters = {}
    for r in tables.read("cluster_loops.csv"):
        total = clusters.setdefault((r["U"], r["shape"], r["perimeter"], r["area"]), np.zeros(2))
        total += (20 if r["initial_pair"] else 8) / 28 * np.array([r["value"], r["shuffled"]])
    shapes = {key[2:] for key in clusters}
    from_random = [max(abs(a / b - 1) for key, (a, b) in clusters.items() if key[0] == U) for U in (4, 0)]
    report.numbers(
        "the loops of {} shapes ({} to {} sites) differ",
        len(shapes),
        min(p for p, _ in shapes),
        max(p for p, _ in shapes),
    )
    report.numbers(r"from random positions by at most {}\% at $U=4$ and {}\% at $U=0$", *map(percent, from_random))
    by_area = {r["area"]: r for r in areas}
    report.numbers(
        "the mitigated loops also grow with the enclosed area, from {} at area 7 to {} at area 13",
        by_area[7]["mitigated"],
        by_area[13]["mitigated"],
    )
    report.numbers(
        "nearly flat between {} and {} for areas 7 to 15. The shuffled bitstrings give {} for every area",
        min(r["published"] for r in areas),
        max(r["published"] for r in areas),
        areas[0]["shuffled"],
    )
    right = {r["area"]: r["value"] for r in right if r["perimeter"] == 16}
    report.numbers("show no growth either, giving {} at area 7 and {} at area 15", right[7], right[15])
    report.numbers(
        "The slope of this map rises from {} at area 7 to {} at area 13", by_area[7]["factor"], by_area[13]["factor"]
    )
    report.statement(
        "applies to the loops of each shape a linear map",
        max(
            r["largest_residual"] / r["mitigated"]
            for r in tables.read("trapped_ion_loops.csv", U=4, first_time=0.1, selection="all")
        ),
        0,
        0.02,
    )
    report.numbers(
        r"whose site lies on {}\% of the loops with area 7 and on none of those with area 14 or 15",
        percent(by_area[7]["through_doublon"]),
    )
    report.statement("on none of those with area 14 or 15", max(by_area[a]["through_doublon"] for a in (14, 15)), 0, 0)

    ideal, free = ({r["area"]: r for r in rows(0, s) if r["perimeter"] == 16} for s in ("exact_circuit", "device"))
    first, last = (ideal[a]["value"] for a in (7, 13))
    report.numbers(
        r"From area 7 to 13 the exact loops grow by {}\%, from {} to {}", percent(last / first - 1), first, last
    )
    growth = [free[13][column] / free[7][column] for column in ("mitigated", "tensor_network", "published")]
    scatter = {a: r["factor"] * r["value_error"] for a, r in free.items()}
    report.numbers(
        "the mitigated loops grow by a factor of {}, from {} to {}, and those of the tensor network by {}",
        growth[0],
        *[(free[a]["mitigated"], scatter[a]) for a in (7, 13)],
        growth[1],
    )
    report.statement(
        "they grow much less with the area than the mitigated ones", (last / first - 1) / (growth[0] - 1), 0, 0.3
    )
    sizes = [free[a]["published"] / ideal[a]["value"] for a in free]
    report.statement("the raw loops are about half as large as the exact ones", float(np.mean(sizes)), 0.4, 0.6)
    report.numbers("as the exact ones and grow by a factor of {}", growth[2])
    released = {a: r["mitigated_error"] for a, r in free.items()}
    report.numbers("the errors of the release ({} at area 7 and {} at area 13)", released[7], released[13])
    for sentence, errors, areas in (
        ("by more than two standard errors only at area 7", scatter, {7}),
        ("they do so at areas 7 and 8", released, {7, 8}),
    ):
        away = {
            a
            for a, r in free.items()
            if abs(r["mitigated"] - ideal[a]["value"]) > 2 * math.hypot(errors[a], ideal[a]["value_error"])
        }
        report.statement(sentence, float(away == areas), 1, 1)


def deviation_in_errors(row):
    return abs(row["difference"] / row["difference_error"])


def methods_and_checks(report):
    fits = [r["rms_residual"] for r in tables.read("random_fits.csv", series="paper")]
    report.numbers("The constraints have an rms residual of {}", float(np.mean(fits)))
    report.numbers(
        r"The set with all neighbours adds the {} values of $\langle ZZ\rangle$ for opposite spins",
        len(constrained_pairs(6, True)) - len(constrained_pairs(6)),
    )
    report.numbers("with that of the random model at the {} late times", len(LATE))
    rows = tables.read("cluster_random.csv") + tables.read("open_lattice_random.csv")
    report.numbers(
        "for the exact states of 20 sites none is missed by more than {}",
        max(r["largest_residual"] for r in rows),
    )
    ratio = np.concatenate(
        [
            join(random["paper"], *s, ALL_TIMES) / join(second_run, *s, ALL_TIMES)
            for s in ((L, flux, U) for L, flux in SETS for U in (0, 4, 8))
        ]
    )
    report.statement(
        r"the two runs differ by 1 to 2\% (rms) for a single time and distance",
        percent(float(np.mean((ratio - 1) ** 2)) ** 0.5),
        1,
        2,
    )
    late = [(6, flux, U) for flux in ("0", "pi") for U in (0, 4)]
    without = [deviation(random["on_site"], published, *s, LATE) for s in late]
    other = {"0": "pi", "pi": "0"}
    swapped = [
        relative_rms(join(random["paper"], L, other[flux], U, LATE), join(published, L, flux, U, LATE))
        for L, flux, U in late
    ]
    report.numbers(
        r"misses the published late-time lines by {}--{}\%, while one with the constraints of the other flux misses them by {}--{}\%",
        *map(percent, (min(without), max(without), min(swapped), max(swapped))),
    )
    report.numbers("where the published doublon density is below {}", SMALLEST_DENSITY)
    runs = {L: tables.read("exact_runs.csv", size=L) for L in (5, 6)}
    count = {
        L: (
            r[0]["threads"] * r[0]["chains_per_thread"] * r[0]["samples_per_chain"],
            r[0]["threads"] * r[0]["chains_per_thread"],
        )
        for L, r in runs.items()
    }
    report.numbers(
        r"we draw {} correlated snapshots per time from {} independent chains on $5\times5$ sites and {} from {} chains on $6\times6$",
        *count[5],
        *count[6],
    )
    for L in (5, 6):
        factor = float(np.median([r["error_over_independent"] for r in runs[L]]))
        report.statement("gives errors two to three times as large as for independent snapshots", factor, 2, 3)
    relative = np.concatenate([exact_error[s][k] / exact[s][k] for s in exact for k in exact[s] if k[3] >= 0.55])
    report.numbers(
        r"Statistical errors from the scatter between chains are about {}\% of the line for one time and distance",
        percent(float(np.median(relative))),
    )
    report.statement(
        "its samples agree with the published exact two-point functions within statistical errors",
        float(np.mean([r["rms_z_two_point"] for L in runs for r in runs[L] if r["rms_z_two_point"]])),
        0.9,
        1.1,
    )
    report.numbers(
        "The samples on 20 and 28 sites agree with the exact local averages, with an rms deviation of at most {} standard "
        "errors at every time",
        max(r["samples_rms_z"] for r in tables.read("local_values_clusters.csv", U=0)),
    )
    raw = [deviation(measured["raw"], published_raw, L, flux, U, ALL_TIMES) for L, flux in SETS for U in (0, 4, 8)]
    report.statement(
        r"to about 1\% for $t\ge0.25$ across both sizes, both fluxes and all $U$", percent(max(raw)), 0, 1.5
    )
    first = {}
    for steps in (1, 2, 3):
        lines = tables.lines("first_times.csv", steps=steps, size=5, flux="0", U=0)
        first[steps] = [relative_rms(lines[5, "0", 0, t], published_raw[5, "0", 0, t]) for t in (0.05, 0.1, 0.15, 0.2)]
    best = np.min([first[1], first[2]], 0)
    report.statement(
        r"The first four times use circuits with one or two Trotter steps",
        float(max(best / np.array(first[3]))),
        0,
        0.5,
    )
    rows = {(r["U"], r["time"], r["distance"], r["series"]): r["value"] for r in tables.read("trapped_ion_lines.csv")}
    difference = [abs(rows[*k, "device"] - v) for (*k, name), v in rows.items() if name == "device_from_shots"]
    difference += [abs(r["published"] - r["value"]) for r in tables.read("trapped_ion_loops.csv") if r["published"]]
    # The published values have three decimals or fewer digits, so 0.0005 is the largest rounding error.
    report.statement(r"we reproduce the raw line and loop values to rounding", max(difference), 0, 0.00051)


NOT_RECOMPUTED = """
Numbers that this script does not recompute
  Read from the papers and the data descriptions of the two experiments: 72 and 56 qubits, 200,000 shots
    per time from 20 compiled circuits with 10,000 shots each, kernel length scale 0.4, the fit of the loop
    mitigation at t <= 0.3, all quotations.
  The numbers 2^11 and 2^16 of Slater determinants follow from the 11 and 16 singlets of the initial states.
  Settings of our own runs: 2 x 10^5 configurations, penalties 10^-4 and 10^-3 (see hdlines/random_model.py),
    4 x 10^5 exact samples per time on 20 sites, for the clusters mixed with weights 20/28 and 8/28 and with a
    time step of 0.1, 8 x 10^5 random configurations and a time step of 0.05 for the open 5 x 4 lattice.
  Agreement with the published exact densities to better than 10^-10: the tables have six decimals. The
    script regenerate/local_values.py compares at full precision; it needs the published files.
  Checks on 2 x 2, 3 x 3, 4 x 2 and 4 x 4 sites and on 12 sites: check_small_systems.py.
  Agreement of the exact samples on 28 sites with exact local averages: regenerate/trapped_ion.py prints it.
  Agreement of the closed loops at U = 0 with arXiv:2604.26813 and arXiv:2609.40187 within about two standard
    errors: read off Fig. 4 of the second paper, numbers in supplementary/limitations.md.
  Difference of up to 0.0004 and 1% between two implementations of the random model for the open 5 x 4
    lattice: the second one is not part of this package, numbers in supplementary/limitations.md.
"""


def main():
    report = Report()
    for name, part in (
        ("Abstract and introduction", abstract_and_introduction),
        ("Results and discussion", results),
        ("Note 1, raw samples", bond_counting),
        ("Note 2, random bitstrings", random_bitstrings),
        ("Note 3, exact lines at U = 0", exact_result),
        ("Note 4, interacting states", interacting_states),
        ("Note 5, string contrast", string_contrast),
        ("Notes 6 and 7, trapped ions", trapped_ions),
        ("Methods and Note 8", methods_and_checks),
    ):
        report.section = name
        part(report)
    fine = report.show()
    print(NOT_RECOMPUTED)
    sys.exit(0 if fine else 1)


if __name__ == "__main__":
    main()
