"""Recompute the results of the note, the documents and the bound from the tables in data/. Prints one line per claim, exits with 1 on failure."""
import sys

import numpy as np

import results as r
from common import DATA, read, value
from results import TEMPERATURES

sys.path.insert(0, str(DATA.parent / "code/src"))
import frame  # noqa: E402
from bound import check  # noqa: E402

FAILED = []
# Eq. (2) with one hole, Table I: sites, t', deviation (%) at the three temperatures from the mean over boundaries and from the periodic torus, smallest one with the hole at rest
LOCAL = ((16, 0.14, (7, 17, 23), (43, 44, 48), 108), (16, -0.14, (8, 20, 37), (82, 84, 96), 146),
       (20, 0.14, (7, 11, 13), (9, 13, 17), 89), (20, -0.14, (6, 11, 20), (10, 16, 21), 105))
# Cluster with exact spins elsewhere: sites, smallest and largest deviation (%) from the mean and from the periodic torus
CLUSTER = ((12, (9, 46), (13, 51)), (16, (7, 35), (42, 93)), (20, (6, 18), (9, 21)))
ACROSS = (-0.044, -0.042, -0.103, -0.103)


def claim(text, found, stated, digits=0):
    """Compare numbers after rounding to the digits given in the text."""
    found, stated = (np.atleast_1d(x).astype(float) for x in (found, stated))
    ok = np.array_equal(np.round(found, digits), np.round(stated, digits))
    print("ok  " if ok else "FAIL", text, "|", *np.round(found, digits + 1))
    if not ok:
        FAILED.append(text)


def percent(x):
    return 100 * np.asarray(x)


def agreement(theory):
    """Number of predictions, and of those within two combined standard errors."""
    rows = [x for x in read("comparison.csv", theory=theory) if x["prediction"] != ""]
    error = np.array([x["err_lo"] if x["residual"] < 0 else x["err_hi"] for x in rows])
    residual = np.abs([x["residual"] for x in rows])
    return len(rows), np.sum(residual <= 2 * np.hypot(error, [x["mc_se"] for x in rows]))


def experiment():
    claim("signed sum: predictions, within two standard errors", agreement("signed"), (158, 85))
    claim("positive mixture: predictions, within two standard errors", agreement("unsigned"), (192, 17))
    T = [x["T"] for x in read("comparison.csv", theory="signed")]
    claim("lowest and highest T/t", (min(T), max(T)), (0.22, 0.46), 2)
    doping, measured, _, signed, _ = r.experiment("3E", "signed")
    mixture = list(r.experiment("3E", "unsigned"))[3]
    claim("across a dopant: settings, antiparallel in the experiment and in the signed sum", (len(doping), (measured < 0).sum(), (signed < 0).sum()), (15, 15, 15))
    claim("across a hole: calculated over measured", signed[doping < 0].mean() / measured[doping < 0].mean(), 0.5, 1)
    claim("across a doublon: calculated over measured", signed[doping > 0].mean() / measured[doping > 0].mean(), 1.0, 1)
    claim("across a dopant, positive mixture: smallest and largest", (mixture.min(), mixture.max()), (-0.001, 0.011), 3)
    doping, value, _, prediction, _ = r.experiment("2B", "signed")
    far = np.abs(doping) > 0.15
    claim("diagonal correlation beyond 15% doping: mean difference between signed sum and experiment", np.mean(prediction[far] - value[far]), 0.009, 3)
    doping, measured, _, _, _ = r.experiment("3E", "signed")
    claim("measured across a hole: weakest and strongest", (measured[doping < 0].max(), measured[doping < 0].min()), (-0.013, -0.041), 3)
    claim("measured across a doublon: weakest and strongest", (measured[doping > 0].max(), measured[doping > 0].min()), (-0.022, -0.080), 3)


def bound():
    count, failed = check(561)
    claim("bound -0.187: disks, matrices that fail", (count, failed), (203, 0))
    doping, near, near_error, *_ = r.experiment("2A", "signed")
    _, diagonal, diagonal_error, *_ = r.experiment("2B", "signed")
    below = near + near_error + (diagonal + diagonal_error) / 2 < -0.187
    claim("settings below the bound with their error bars, of all", (below.sum(), len(doping)), (5, 34))
    claim("largest doping of these settings below 0.03", np.abs(doping[below]).max() < 0.03, True)
    raw, error = 0.98**2 * (near + diagonal / 2)[below], 0.98**2 * (near_error + diagonal_error / 2)[below]  # without the correction for the detection fidelity
    claim("the same without the correction for the fidelity: weakest central value, and the next one with its error bar", (raw.max(), np.sort(raw + error)[-2]), (-0.1862, -0.1876), 4)


def superpositions():
    plain, windows = r.superposition_ratio(0.25), r.window_ratio(0.25)
    claim("superposition, T = t/4: C(1) too small by (%), 12, 16, 36, 64 sites", percent([1 - plain[n][0] for n in (12, 16, 36, 64)]), (11, 17, 32, 39))
    pair = read("dopants_twelve_sites.csv", electrons=11, tprime=-0.14, T=0.25, observable="hole: across")[0]
    claim("superposition, one hole on 12 sites, T = t/4, t' < 0: pair across the hole too weak by (%)", percent(1 - pair["single exchanges"] / pair["exact"]), 40)
    claim("windows, T = t/4: largest deviation (%) on 16, 36, 64 sites", max(percent(abs(windows[n][0] - 1)) for n in (16, 36, 64)), 2)
    claim("factor of the reference without doublons", [r.no_doublon_factor(T) for T in TEMPERATURES], (1.092, 1.095, 1.099), 3)
    for window, stated in (("3x3", (9, 5, 4)), ("4x4", (35, 27, 24))):
        found = r.window_ratio(0.25, "double", window)
        claim(f"superposition inside {window} windows, T = t/4: C(1) too large by (%), 16, 36 and 64 sites", percent([found[n][0] - 1 for n in (16, 36, 64)]), stated)


def moving_frame():
    claim("Eq. (3): hops compared, differences, and their common sign", (*frame.check()[:2], *frame.check()[2]), (960, 0, -1))
    rows = read("one_determinant.csv")
    claim("configurations in which a hop or its derivative is not zero, of 12000", [sum(x[k] for x in rows) for k in ("nonzero_hopping", "nonzero_derivative", "configurations")], (0, 0, 12000))
    for tprime, stated in ((0.14, (124, 68, 9, 11)), (-0.14, (115, 46, 22, 11))):
        found = [r.deviation(r.cluster_near, 20, tprime, 0.3333, shape) for shape in r.CLUSTERS]
        claim(f"20 sites, T = t/3, t' = {tprime}: deviation (%) for clusters of 1, 5, 9, 13 sites", percent(found), stated)
    exchanges = [r.limited_deviation(sites, 0.14, 0.25, limits) for sites in (12, 16) for limits in ("2,1", "2,2")]
    claim("two hops with one or two exchanges, T = t/4, t' > 0 (%): 12 sites, 16 sites", percent(exchanges), (30, 5, 19, 7))


def local_weights():
    def both(calculation, sites, tprime, cluster="diamond"):
        return [percent([r.deviation(calculation, sites, tprime, T, cluster, boundary) for T in TEMPERATURES]) for boundary in ("mean", "periodic")]

    exact, pulls = read("clusters.csv", weights="exact"), []
    for x in read("boundaries.csv", boundary="periodic"):
        if x["sites"] < 20:
            pulls.append((x["value"] - value(exact, sites=x["sites"], tprime=x["tprime"], T=x["T"], observable=x["observable"])) / max(x["error"], 1e-5))
    claim("random vectors against exact sums on 12 and 16 sites: rms and largest difference in standard errors", (np.sqrt(np.mean(np.square(pulls))), np.abs(pulls).max()), (1.0, 2.1), 1)
    for sites, tprime, stated, periodic, rest in LOCAL:
        found = both(r.local_near, sites, tprime)
        claim(f"Eq. (2), {sites} sites, t' = {tprime}: deviation (%) from the mean over boundaries", found[0], stated)
        claim("   from the periodic torus", found[1], periodic)
        claim("   with the hole at rest, smallest", min(both(r.local_near, sites, tprime, "pinned")[0]), rest)
    for sites, stated, periodic in CLUSTER:
        found = np.concatenate([both(r.cluster_near, sites, t) for t in (0.14, -0.14)], axis=1)
        claim(f"cluster with exact spins elsewhere, {sites} sites: smallest and largest deviation (%) from the mean", (found[0].min(), found[0].max()), stated)
        claim("   from the periodic torus", (found[1].min(), found[1].max()), periodic)
    claim("pair across the hole, 20 sites, T = t/3: t' > 0 exact, local; t' < 0 exact, local", [f(t, 0.3333, 20)[0][2] for t in (0.14, -0.14) for f in (r.exact_near, r.local_near)], ACROSS, 3)
    claim("the same on 144 sites", [r.local_near(t, 0.3333, 144)[0][2] for t in (0.14, -0.14)], (-0.059, -0.115), 3)
    single = {t: percent([(r.local_near(t, T, 20)[0] - r.exact_near(t, T, 20)[0]) / np.abs(r.exact_near(t, T, 20)[0]) for T in TEMPERATURES]) for t in (0.14, -0.14)}
    claim("single correlations on 20 sites: largest deviation (%) across the hole, of the diamond bond", [max(np.abs(x[:, k]).max() for x in single.values()) for k in (2, 1)], (5, 13))
    claim("   square bond, t' < 0", single[-0.14][:, 0], (14, 33, 56))
    claim("   square bond, t' > 0: exact and local at T = t/3, exact and local at t/4", [f(0.14, T, 20)[0][0] for T in (0.3333, 0.25) for f in (r.exact_near, r.local_near)], (-0.001, 0.007, 0.004, 0.021), 3)
    errors = [np.abs(r.local_near(t, T, n)[0] - r.exact_near(t, T, n)[0]) for n in (16, 20) for t in (0.14, -0.14) for T in (0.3333, 0.25)]
    claim("more than half of the error in the square bond at T = t/3 and t/4, 16 and 20 sites", all(x[0] > x.sum() / 2 for x in errors), True)
    claim("across the hole on 16 sites, T = t/4, t' > 0: exact and local", [f(0.14, 0.25, 16)[0][2] for f in (r.exact_near, r.local_near)], (0.022, 0.010), 3)
    claim("all three correlations larger on 144 than on 20 sites at T = t/3", all((np.abs(r.local_near(t, 0.3333, 144)[0]) > np.abs(r.local_near(t, 0.3333, 20)[0])).all() for t in (0.14, -0.14)), True)
    for tprime, bond, mean, stated in ((0.14, "square bond", "C2(1)", (0.036, 0.032)), (-0.14, "square bond", "C2(1)", (0.047, 0.044)),
                                       (0.14, "diamond bond", "C2(sqrt2)", (-0.033, -0.022)), (-0.14, "diamond bond", "C2(sqrt2)", (-0.027, -0.021))):
        small, large = (read("local_weights.csv", sites=n, tprime=tprime, T=0.3333, cluster="diamond") for n in (20, 144))
        claim(f"{bond}, t' = {tprime}: change from 20 to 144 sites and the part from the subtracted mean", [value(large, observable=bond) - value(small, observable=bond), value(small, observable=mean) - value(large, observable=mean)], stated, 3)
    for tprime, T, stated in ((0.14, 0.3333, (9, 11)), (-0.14, 0.3333, (23, 11)), (0.14, 0.25, (19, 13)), (-0.14, 0.25, (41, 20))):
        claim(f"Eq. (2), 20 sites, t' = {tprime}, T = {T}: deviation (%) for clusters of 9 and 13 sites", percent([r.deviation(r.local_near, 20, tprime, T, shape) for shape in ("square", "diamond")]), stated)


def model():
    second = value(read("clusters.csv", sites=12, tprime=0.14, T=0.25, weights="exact"), observable="C2(1)")
    full = read("dopants_twelve_sites.csv", electrons=11, tprime=0.14, U=11.2, T=0.25)
    for u, stated in ((11.2, 0.0813), (22.4, 0.0112), (44.8, 0.0019), (179.2, 0.0001)):
        rows = read("second_order.csv", U=u)
        claim(f"8 sites, U = {u}: largest difference between second order and Hubbard", max(abs(x["hubbard"] - x["second_order"]) for x in rows), stated, 4)
    claim("one hole on 12 sites, T = t/4, C(1): second order, Hubbard, Hubbard without doublons", (second, value(full, "exact", observable="C2(1)"), value(full, "exact_without_doublons", observable="C2(1)")), (-0.245, -0.178, -0.195), 3)
    for tprime, all_states, projected in ((0.14, (92, 101, 105), (32, 42, 49)), (-0.14, (34, 37, 37), (17, 15, 13))):
        for column, stated in (("exact", all_states), ("exact_without_doublons", projected)):
            found = [r.model_deviation(tprime, T, column) for T in TEMPERATURES]
            claim(f"one hole on 12 sites, t' = {tprime}: deviation (%) of the second-order model next to the hole from the Hubbard model ({column})", percent(found), stated)


if __name__ == "__main__":
    for part in (experiment, bound, superpositions, moving_frame, local_weights, model):
        part()
    print("FAILED:" if FAILED else "all claims agree with the tables", *FAILED, sep="\n" if FAILED else " ")
    sys.exit(bool(FAILED))
