"""Print the numbers of supplementary/checks.md and supplementary/figures.md.

usage: checks.py
"""
import ast
from collections import Counter

import numpy as np
from scipy.constants import pi
from scipy.interpolate import PchipInterpolator
from scipy.stats import rice

from common import ROOT, read
from compare import SPINS, at, dmrg_ten_ions, in_time, select, variational_ten_ions
from two_ions import COULOMB, STEP
from uniform_crossings import crossings, curve, lowest, projected_lower_from

ROWS = read("comparison.csv")
TEN = ("2a", "2b", "2c", "2d", "2e")
LISTED = {  # frequencies of the vibrations in kHz that the supplement of the paper lists for Fig. 3
    2: (-29.25, 29.25),
    4: (-29.4, -5.1, 15.2, 29.3),
    16: (-62.8, -50.0, -37.0, -26.0, -14.0, -4.0, 6.2, 15.2, 23.8, 31.6, 38.9, 45.5, 51.4, 56.4, 60.4, 63.0),
}
TIMES = {  # figure and number of ions: times in ms at which the ramp has the couplings of the measured points, see coupling_axes()
    ("2f", 2): (0.15, 0.3, 0.4, 0.45, 0.5, 0.55, 0.6, 0.7, 0.8, 0.9),
    ("2f", 6): (0.1, 0.4, 0.7, 0.8, 0.85, 0.9, 0.95, 1, 1.05, 1.1, 1.2, 1.3, 1.4, 1.5),
    ("2a", 10): (0.4, 0.7, 0.9, 1, 1.05, 1.1, 1.15, 1.2, 1.3),
    ("2f", 14): (0.3, 0.6, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1),
    ("S6d", 14): (0.3, 0.6, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1),
    ("2f", 16): (0.4, 0.9, 1, 1.1, 1.2, 1.25, 1.35, 1.45, 1.5),
}
DETECTION = [1 - (1 - 0.05) * (1 - 4 * e) for e in (0.02, 0.03)]  # loss of the correlation for the correlated error of 5% and the fidelity of 98 and 97% in the paper


def show(name, *values):
    print(f"  {name}: " + ", ".join(f"{v:.4g}" if isinstance(v, (float, np.floating)) else str(v) for v in values))


def rows(theory=None, **chosen):
    return [r for r in ROWS if theory in (None, r["theory"]) and all(r[k] == v for k, v in chosen.items())]


def column(chosen, key):
    return np.array([r[key] for r in chosen])


def compatible(chosen):
    """Number of points whose error bar reaches the range of the prediction with a drift of the trap."""
    v, e, low, high = (column(chosen, k) for k in ("value", "error", "low", "high"))
    return int(((v + e >= low) & (v - e <= high)).sum())


def score(chosen):
    """Points, median error bar, mean absolute and mean deviation, points within the error bars, and points compatible with the drift of the trap."""
    d, e = (column(chosen, k) for k in ("residual", "error"))
    drift = compatible(chosen) if np.isfinite(column(chosen, "low")).all() else "-"
    return f"{len(d)} points, error bar {np.median(e):.3f}, deviation {np.abs(d).mean():.3f} (mean {d.mean():+.3f}), within {int((np.abs(d) <= e).sum())}, with drift {drift}, " + ", ".join(
        f"{k} {n}" for k, n in sorted(Counter(r["finding"] for r in chosen).items()))


def chains():
    """Distances (um), measured frequencies (MHz) and detunings of the two lasers (kHz) for the chains of Fig. 2 and of Fig. 3.

    They are constants of code/src/chains.py, which cannot be imported here because it needs gaussianx.
    """
    code = ast.parse((ROOT / "code/src/chains.py").read_text(encoding="utf-8"))
    return [ast.literal_eval(node.value) for node in code.body if isinstance(node, ast.AnnAssign)]


def vibrations(distances, measured, blue, red):
    """Frequencies of the vibrations in kHz relative to the lasers, from the equations of motion of the ions. The highest measured one is the trap frequency."""
    x = np.r_[0, np.cumsum(distances)] * 1e-6
    distance = np.abs(x[:, None] - x)
    np.fill_diagonal(distance, np.inf)
    coupling = COULOMB / distance**3 / (2e6 * pi) ** 2
    squares = np.linalg.eigvalsh(np.diag(max(measured) ** 2 - coupling.sum(1)) + coupling)
    return 1e3 * (np.sqrt(squares) - max(measured)) + (blue - red) / 2


def parameters():
    print("Vibrations from the distances between the ions")
    slow, sudden = chains()
    show("Fig. 3, largest difference in kHz from the values in the paper, 2, 4 and 16 ions", *(np.abs(vibrations(*sudden[n]) - LISTED[n]).max() for n in LISTED))
    stored = {r["n_sites"]: r["gc_mf_khz"] for r in read("qpt_exp_sizes_bands.csv")}
    for n, (distances, measured, blue, red) in slow.items():
        show(f"Fig. 2, {n} ions, lowest vibration in kHz: from scratch, from the tables, from the measured spectrum", vibrations(distances, measured, blue, red)[0],
             8 * stored[n] ** 2 / (blue + red), (blue - red) / 2 - 1e3 * (max(measured) - min(measured)))


def couplings(figure, n):
    """Couplings of the measured points in the unit of the figure."""
    return np.array(sorted({r["g_khz" if figure == "2a" else "g_over_gc"] for r in read("measured.csv") if r["figure"] == figure and r["n_ions"] == n}))


def ramp_shapes(times):
    """The ramp of the paper and the sine of it, without their constants, for times in ms."""
    rise = 1 - np.exp(-np.array(times))
    return rise, np.sin(pi / 4 * rise)


def coupling_axes():
    """Do the couplings of the measured points follow the ramp? Largest relative deviation from a (1 - exp(-t)) and from a sin(pi / 4 (1 - exp(-t))), t in ms.

    The last number is the constant that improves the better one of the two fits most. It would be -0.054 for points that are displaced like the published line of two ions.
    """
    for (figure, n), times in TIMES.items():
        x, shapes = couplings(figure, n), ramp_shapes(times)
        errors = [np.abs((f @ x) / (f @ f) * f / x - 1).max() for f in shapes]
        yield figure, n, *errors, np.polyfit(shapes[np.argmin(errors)], x, 1)[1]


def common_drift():
    """One shift of the trap frequency for all five pairs of ten ions that were measured at one coupling.

    Coupling, largest number of pairs within the error bar, and the shift in kHz with the smallest sum of squared deviations and this sum.
    The logarithm of the variational correlation is interpolated between the three calculated trap frequencies.
    """
    shifts = np.linspace(-0.3, 0.3, 601)
    for g in column(rows("dmrg", figure="2a"), "g_khz"):
        squares = []
        for d, figure in enumerate(TEN, 1):
            point = min(rows("dmrg", figure=figure), key=lambda r: abs(r["g_khz"] - g))
            model = np.exp(np.interp(shifts, (-0.3, 0, 0.3), np.log([at(c, point["g_khz"]) for c in variational_ten_ions(d)])))
            squares.append(((model - point["value"]) / point["error"]) ** 2)
        total = np.sum(squares, axis=0)
        yield g, int((np.array(squares) <= 1).sum(0).max()), shifts[total.argmin()], total.min()


def central_ions(low, sizes=(6, 10, 14, 16), theory=None):
    """The points of the two central ions above the ratio `low` to the critical coupling, with this ratio.

    Without `theory` the calculation is the best one: exact for two ions, DMRG for ten, and the variational state for the others.
    """
    critical = read("dmrg_ten_ions.csv")[0]["gc_mf_khz"]
    for n in sizes:
        best = {2: "exact", 10: "dmrg"}.get(n, "variational")
        for r in rows(theory or best, figure="2a" if n == 10 else "2f", n_ions=n):
            ratio = r["g_khz"] / critical if n == 10 else r["g_over_gc"]
            if ratio > low:
                yield ratio, r


def central_pairs(**chosen):
    """Measured over calculated correlation of the central ions above 1.1 times the critical coupling."""
    return [r["value"] / r["prediction"] for _, r in central_ions(1.1, **chosen)]


def central_pairs_on_the_sine():
    """The points of ten, 14 and 16 ions above 1.1 times the critical coupling, if their couplings followed the sine of the ramp.

    Number of ions, factor of the coupling, and measured over calculated correlation. The constant is the one between the two figures with 14 ions.
    """
    def sine_over_ramp(times):
        ramp, sine = ramp_shapes(times)
        return sine / ramp
    constant = np.mean(couplings("S6d", 14) / couplings("2f", 14) / sine_over_ramp(TIMES["2f", 14]))
    for figure, n in (("2a", 10), ("2f", 14), ("2f", 16)):
        x, y = dmrg_ten_ions(1) if n == 10 else select("qpt_exp_sizes_bands.csv", "g_over_gc", "C_center_scaled", n_sites=n, trap_shift_khz=0)
        critical = read("dmrg_ten_ions.csv")[0]["gc_mf_khz"] if n == 10 else 1
        factor = constant * sine_over_ramp(TIMES[figure, n])
        measured = {r["g_khz" if n == 10 else "g_over_gc"]: r["value"] for r in read("measured.csv") if r["figure"] == figure and r["n_ions"] == n}
        for g, f in zip(couplings(figure, n), factor):
            if g * f > 1.1 * critical:
                yield n, f, measured[g] / PchipInterpolator(x, y)(g * f)


def left_after_detection(point):
    """Smallest prediction with the drift and the larger loss by detection, minus the measured value, in error bars."""
    return (point["low"] * (1 - max(DETECTION)) - point["value"]) / point["error"]


def best_contrast(prediction, value, error):
    """Factor on the prediction that fits the measured values best, weighted with their error bars."""
    return (prediction * value / error**2).sum() / (prediction * prediction / error**2).sum()


def amplitude_bias(point):
    """How much a correlation comes out too large on average, because it is the amplitude of a fitted oscillation whose two components have the printed error."""
    return rice.mean(point["prediction"] / point["error"], scale=point["error"]) - point["prediction"]


def delay(start):
    """Shift in time, in microseconds, that brings the exact evolution of two ions at 7 kHz closest to the measured one during 0.1 ms."""
    exact = in_time("two_ions_evolution.csv", "sz", run="switched on", trap_shift_khz=0)
    t, z, e = (column([r for r in rows("exact", figure="3a", g_khz=7) if start <= r["t_us"] < start + 100], k) for k in ("t_us", "value", "error"))

    def misfit(shift):
        p = exact(np.clip(t + shift, 0, 400))
        a, b = np.polyfit(p, z, 1, w=1 / e)  # the contrast and the offset are free
        return (((a * p + b - z) / e) ** 2).sum()

    return min(np.arange(-15, 15.1, 0.5), key=misfit)


def ground_states():
    print("Ten ions, Figs. 2(a) to 2(e)")
    for theory in ("published", "dmrg", "variational"):
        for f in TEN:
            print(f"  {theory} {f}: {score(rows(theory, figure=f))}")
        print(f"  {theory} all: {score([r for r in rows(theory) if r['figure'] in TEN])}")
    for g in (5.3808, 5.6015):
        near, far = (rows("dmrg", figure=f, g_khz=g)[0] for f in ("2a", "2e"))
        ratio = far["value"] / near["value"]
        show(f"farthest over nearest pair at {g} kHz: measured, its error", ratio, ratio * np.hypot(far["error"] / far["value"], near["error"] / near["value"]))
        show("  published, DMRG", *(rows(t, figure="2e", g_khz=g)[0]["prediction"] / rows(t, figure="2a", g_khz=g)[0]["prediction"] for t in ("published", "dmrg")))
        show("  measured over DMRG for the five pairs", *(rows("dmrg", figure=f, g_khz=g)[0]["value"] / rows("dmrg", figure=f, g_khz=g)[0]["prediction"] for f in TEN))
    weak = [r["value"] for r in rows("dmrg", figure="2e") if r["g_khz"] < 4]
    show("farthest pair below 4 kHz, measured", *weak)
    for g in (5.3808, 5.6015):
        near, far = (rows("dmrg", figure=f, g_khz=g)[0]["value"] for f in ("2a", "2e"))
        show(f"  ratio at {g} kHz after 0.03 is subtracted from both", (far - 0.03) / (near - 0.03))
    show("ten ions, points outside the band of the drift by more than the error bar: pair (panel), coupling, measured, lowest, highest",
         *(f"{r['figure']} {r['g_khz']:.2f} {r['value']:.3f} [{r['low']:.3f}, {r['high']:.3f}]" for f in TEN for r in rows("dmrg", figure=f) if r["value"] + r["error"] < r["low"] or r["value"] - r["error"] > r["high"]))
    show("farthest pair at the two largest couplings: bias of the evaluation, excess over DMRG", *(f(r) for r in rows("dmrg", figure="2e")[-2:] for f in (amplitude_bias, lambda r: -r["residual"])))
    drift = list(common_drift())
    print("  one shift of the trap frequency for all pairs at one coupling: coupling, pairs within the error bar, best shift, sum of squares")
    for line in drift:
        print("    {:.2f} kHz: {}, {:+.2f} kHz, {:.1f}".format(*line))
    show("  sum over the couplings", sum(n for _, n, _, _ in drift))
    show("largest ratio of the farthest and the nearest pair up to 6 kHz: DMRG, and variational with the lowest mode at 1.7, 2.0, 2.3 kHz",
         max(dmrg_ten_ions(5)[1] / dmrg_ten_ions(1)[1]),
         *(max(far[1] / near[1]) for near, far in zip(variational_ten_ions(1), variational_ten_ions(5))))
    for name, chosen in (("below 4.7 kHz", lambda g: g < 4.7), ("above 4.7 kHz", lambda g: g > 4.7)):
        print(f"  dmrg, all pairs {name}: {score([r for r in rows('dmrg') if r['figure'] in TEN and chosen(r['g_khz'])])}")
    show("ten ions, critical coupling of the mean field for the lowest mode at 1.7, 2.0, 2.3 kHz", *sorted({r["gc_mf_khz"] for r in read("variational_ten_ions.csv")}))
    for g in (5.1369, 5.2619):
        show(f"neighbours at {g} kHz: measured, and variational with the lowest mode at 1.7, 2.0, 2.3 kHz", rows("dmrg", figure="2a", g_khz=g)[0]["value"], *(at(c, g) for c in variational_ten_ions(1)))

    print("Chain lengths, Fig. 2(f)")
    for n in (2, 6, 14, 16):
        for theory in ("exact", "ramp", "published", "variational"):
            if chosen := rows(theory, figure="2f", n_ions=n):
                print(f"  {n} ions, {theory}: {score(chosen)}")
        chosen = [r for _, r in central_ions(1.1, (n,))]
        show(f"measured over calculated above 1.1, {len(chosen)} points: mean of the ratios, smallest, largest", *(f(column(chosen, "value") / column(chosen, "prediction")) for f in (np.mean, np.min, np.max)))
    strong = [r for r in rows("variational", figure="2f", n_ions=6) if r["g_over_gc"] > 1.2]
    show("6 ions above 1.2: measured value plus error bar minus the smallest prediction with drift", *(r["value"] + r["error"] - r["low"] for r in strong))
    print("  central ions above 1.1: smallest prediction with the drift and the larger loss by detection, minus the measured value, in error bars")
    for ratio, r in central_ions(1.1):
        print(f"    {r['n_ions']:g} ions at {ratio:.3f}: {left_after_detection(r):+.1f}")
    show("measured over published above 1.1 for 6 to 16 ions, smallest and largest", *(f(central_pairs(theory="published")) for f in (min, max)))
    for theory in ("exact", "ramp"):
        show(f"2 ions, unscaled correlation, {theory}", *(r["prediction"] / 2**0.25 for r in rows(theory, figure="2f", n_ions=2)))
    show("2 ions, exact, largest value with drift", *(r["high"] / 2**0.25 for r in rows("exact", figure="2f", n_ions=2)))
    measured = rows("exact", figure="2f", n_ions=2)
    show("2 ions, measured", *(r["value"] / 2**0.25 for r in measured))
    show("  and its error", *(r["error"] / 2**0.25 for r in measured))
    above = central_pairs(sizes=(10,))
    show(f"10 ions, measured over DMRG above 1.1, {len(above)} points: mean of the ratios, smallest, largest", np.mean(above), min(above), max(above))
    ten, scaled = (np.array([r["value"] for r in read("measured.csv") if r["figure"] == f and r["n_ions"] == 10]) for f in ("2a", "2f"))
    show("largest difference between the ten ions of Figs. 2(a) and 2(f)", np.abs(ten - scaled / 10**0.25).max())
    a, b = (np.array([r["g_over_gc"] for r in read("measured.csv") if r["figure"] == f and r["n_ions"] == 14]) for f in ("2f", "S6d"))
    show("14 ions: couplings of Fig. S6(d) over those of Fig. 2(f)", *(b / a))

    print("Couplings of the measured points: largest relative deviation from the ramp of the paper, from the same with a sine, and best constant")
    for figure, n, *values in coupling_axes():
        show(f"Fig. {figure}, {n} ions, times from {TIMES[figure, n][0]} to {TIMES[figure, n][-1]} ms", *values)

    pairs = list(central_pairs_on_the_sine())
    for n in (10, 14, 16):
        show(f"{n} ions above 1.1 if the couplings followed the sine: measured over calculated", *(ratio for size, _, ratio in pairs if size == n))
    show("  smallest and largest factor of these couplings", min(f for _, f, _ in pairs), max(f for _, f, _ in pairs))

    print("Published line for two ions")
    x, y = select("published_ground_states.csv", "g_over_gc", "C", figure="2f", n_ions=2)
    exact = PchipInterpolator(*select("two_ions.csv", "g_over_gc", "C"))
    show("published over exact at 0.7, 0.9, 1.0, 1.1, 1.2, 1.4", *(np.interp(g, x, y) / exact(g) for g in (0.7, 0.9, 1.0, 1.1, 1.2, 1.4)))
    step = np.mean([r["g_over_gc"] * STEP / r["g_khz"] for r in read("two_ions_published.csv") if r["g_khz"]])
    for name, moved in (("as drawn", 0), ("moved one step to the right", step)):
        deviation, error = np.array([(np.interp(r["g_over_gc"], x + moved, y) * 2**0.25 - r["value"], r["error"]) for r in rows("exact", figure="2f", n_ions=2)]).T
        show(f"published line {name}: mean absolute deviation of the scaled correlation from the experiment, points within the error bars", np.abs(deviation).mean(), int((np.abs(deviation) <= error).sum()))


def phonon_limit():
    print("Limits of the DMRG, ten ions with the lowest mode at 2 kHz")
    line = {c: {d: dmrg_ten_ions(d, c) for d in range(1, 6)} for c in (9, 10, 11, 24, 30)}
    published = {d: select("published_ground_states.csv", "g_khz", "C", figure=f, curve="nominal") for d, f in enumerate(TEN, 1)}
    show("largest difference between the published line and the limit of 10", max(abs(at(line[10][d], g) - c) for d in published for g, c in published[d].T))
    show("  for the limits 9, 10, 11 at 6 kHz", *(max(abs(at(line[c][d], 6) - published[d][1][-1]) for d in published) for c in (9, 10, 11)))
    show("published over limit 24 for neighbours at the measured couplings and 6 kHz", *(c / at(line[24][1], g) for g, c in published[1].T))
    show("limit 24 over limit 30 at 6 kHz, five pairs", *(at(line[24][d], 6) / at(line[30][d], 6) for d in published))
    wide, seed = ([select("dmrg_ten_ions.csv", "g_khz", "correlation", pair=d, cutoff=24, **k)[1][0] / at(line[24][d], 5.0055) for d in published] for k in ({"max_bond": 40}, {"seed": 2}))
    show("bond dimension 40 over 30 at 5.0 kHz", *wide)
    show("second start over first at 5.0 kHz", *seed)
    variational = {d: variational_ten_ions(d)[1] for d in published}
    show("variational over limit 24 for neighbours", *(c / at(line[24][1], g) for g, c in variational[1].T))
    show("  largest relative difference over all pairs from 5.2 kHz on", max(abs(c / at(line[24][d], g) - 1) for d in published for g, c in variational[d].T if g > 5.2))
    phonons = {(r["g_khz"], r["cutoff"]): r["max_phonons"] for r in read("dmrg_ten_ions.csv")}
    show("mean number of phonons on the ion with the most, at 5.6 and 6 kHz with the limit 24", phonons[5.6015, 24], phonons[6, 24])
    print("Uniform chain of 30 ions at 1.6 times the critical coupling")
    uniform = {k: select("phonon_cutoff.csv", "cutoff", "correlation", chain="uniform", pair=k, max_bond=30, seed=1)[1] for k in ("center", "half")}
    best = {r["g_over_gc"]: r for r in lowest(read("qpt_uniform_scaling.csv")) if r["n_sites"] == 30}[1.6]
    for pair, figure, key in (("center", "S5d", "C_center"), ("half", "S5a", "C_half")):
        x, y = select("published_ground_states.csv", "g_over_gc", "C_scaled", figure=figure, n_ions=30)
        show(f"{pair}: published scaled value, DMRG with the limits 10, 14, 20, 30, 40, variational", y[np.argmin(abs(x - 1.6))], *(30**0.25 * uniform[pair]), best[f"{key}_scaled"])
    show("mean number of phonons on the ion with the most, with the limits 10 and 40", *select("phonon_cutoff.csv", "cutoff", "max_phonons", chain="uniform", pair="center", max_bond=30, seed=1)[1][[0, -1]])
    wide = {k: select("phonon_cutoff.csv", "cutoff", "correlation", chain="uniform", pair=k, max_bond=48)[1][0] / uniform[k][0] for k in uniform}
    show("bond dimension 48 over 30 with the limit 10, central and half chain", *wide.values())
    show("ten ions at 6 kHz with the lowest mode at 2.13 kHz: limits 10, 14, 20, 30 and variational", *select("phonon_cutoff.csv", "cutoff", "correlation", chain="calibrated", pair=1, max_bond=30, seed=1)[1],
         select("qpt_exp_n10_pairs.csv", "g_khz", "C_d1", trap_shift_khz=0)[1][-1])


def evolution():
    print("Fig. 3")
    for (f, n), key in SPINS.items():
        for g in sorted({r["g_khz"] for r in rows(figure=f)}):
            for theory in ("exact", "published", "variational", "harmonic"):
                if chosen := rows(theory, figure=f, g_khz=g):
                    print(f"  {f}, {g:g} kHz, {theory}: {score(chosen)}")
            measured = rows("variational", figure=f, g_khz=g)
            t, z, e = (column(measured, k) for k in ("t_us", "value", "error"))
            for theory in ("exact", "variational"):
                if chosen := rows(theory, figure=f, g_khz=g):
                    p, late = column(chosen, "prediction"), t >= 50
                    factor = float(best_contrast(p, z, e))
                    print(f"    {theory}: best contrast {factor:.3f} with deviation {np.abs(factor * p - z).mean():.3f}; deviation with contrast 0.88: {np.abs(0.88 * p - z).mean():.3f}, within {int((np.abs(0.88 * p - z) <= e).sum())}; "
                          f"after 50 us: deviation {np.abs(p - z)[late].mean():.3f}, mean {(p - z)[late].mean():+.3f}, correlation {np.corrcoef(p[late], z[late])[0, 1]:+.2f}, constant {np.abs(z[late] - np.median(z[late])).mean():.3f}")
            show("  first measured value, mean of the measured values", z[0], z.mean())
            show("  largest distance of the error bars from sqrt((1-z^2)/M) for M = 200, 400", *(np.abs(e - np.sqrt((1 - z**2) / m)).max() for m in (200, 400)))
    for f in ("3d", "3e"):
        chosen = [r for r in rows("exact", figure=f, g_khz=6) if 170 <= r["t_us"] <= 230]
        show(f"{f}, 170 to 230 us: measured, exact, and with a trap shift of -0.3, 0.3, 0.7 kHz", column(chosen, "value").mean(), column(chosen, "prediction").mean(),
             *(np.mean([in_time("exact_dynamics_n4_larger_basis.csv", SPINS[f, 4], trap_shift_khz=s)(r["t_us"]) for r in chosen]) for s in (-0.3, 0.3, 0.7)))
        print(f"  {f}, exact, up to 130 us: {score([r for r in rows('exact', figure=f, g_khz=6) if r['t_us'] <= 130])}")
        wide = [r["t_us"] for r in rows("exact", figure=f, g_khz=6) if r["high"] - r["low"] > r["error"]]
        show("  first time at which the drift changes the prediction by more than an error bar, number of such points", wide[0], len(wide))
    wide = [r["t_us"] for r in rows("exact", figure="3a", g_khz=7) if r["high"] - r["low"] > r["error"]]
    show("3a at 7 kHz: the same", wide[0], len(wide))

    show("3a at 7 kHz, shift in us of the exact curve that brings it closest to the measured one, from 0 to 100, 100 to 200, 200 to 300 and 300 to 400 us", *(delay(t) for t in (0, 100, 200, 300)))
    t, z = select("two_ions_evolution.csv", "t_us", "sz", run="switched on", trap_shift_khz=0)
    show("  time in us at which the exact curve returns to its maximum", t[t > 100][np.argmax(z[t > 100])])

    print("Convergence of the evolution of four ions at 6 kHz")
    t = np.arange(0, 401, 2.0)
    keys = ("sz_edge", "sz_mid", "n_loc_edge", "n_loc_mid")
    best = {k: in_time("exact_dynamics_n4_larger_basis.csv", k, trap_shift_khz=0)(t) for k in keys}
    others = {"smaller basis of modes": {k: in_time("exact_dynamics_n4.csv", k, g_khz=6)(t) for k in keys}, "variational": {k: in_time("td_ngsmps_n4.csv", k, g_khz=6)(t) for k in keys},
              "published": {k: in_time("published_dynamics.csv", k, figure="3d-g", g_khz=6)(t) for k in ("sz_edge", "sz_mid", "n_loc_mid")}}
    local = {c: {k: in_time("exact_dynamics_n4_cutoff_s8.csv", k, mode_basis="local", g_khz=6, n_cut=c)(t) for k in keys} for c in (6, 8, 10)}
    for name, run in {**{f"at most {c} phonons per ion": v for c, v in local.items()}, **others}.items():
        print(f"  {name}: " + ", ".join(f"{k} mean {np.abs(v - best[k]).mean():.3f} max {np.abs(v - best[k]).max():.3f}" for k, v in run.items()))
    for limit, run in local.items():
        show(f"at most {limit} phonons per ion: first times in us at which the second spin and its phonons differ from the exact ones by more than 0.05", *(t[np.abs(run[k] - best[k]) > 0.05][0] for k in ("sz_mid", "n_loc_mid")))
    early = t <= 100
    show("variational against exact up to 100 us, two spins: largest difference", *(np.abs(others["variational"][k] - best[k])[early].max() for k in keys[:2]))
    show("variational against exact, two spins: root mean square", *(np.sqrt(((others["variational"][k] - best[k]) ** 2).mean()) for k in keys[:2]))
    for c, run in local.items():
        show(f"published against at most {c} phonons per ion: mean difference of the two spins and of the phonons", *(np.abs(others["published"][k] - run[k]).mean() for k in ("sz_edge", "sz_mid", "n_loc_mid")))
    show("phonons on the second ion at 200 and 300 us: exact, published", *(run["n_loc_mid"][i] for run in (best, others["published"]) for i in (100, 150)))
    entropy = {c: in_time("exact_dynamics_n4_cutoff_s8.csv", "S_bits", mode_basis="local", g_khz=6, n_cut=c)(t) for c in (6, 8)}
    show("largest entropy in bits up to 400 us: published, at most 6, at most 8", in_time("published_dynamics.csv", "S_bits", figure="3d-g", g_khz=6)(t).max(), *(s.max() for s in entropy.values()))
    for g in (2, 7):
        exact, published = (in_time(name, "sz_edge", g_khz=g, **k)(t[1:]) for name, k in (("exact_dynamics_n2.csv", {}), ("published_dynamics.csv", {"figure": "3a-c"})))
        show(f"two ions at {g} kHz, published against exact: mean and largest difference", np.abs(published - exact).mean(), np.abs(published - exact).max())
    for g in (1, 6):
        table = [r for r in read("td_ngsmps_n16.csv") if r["g_khz"] == g]
        energy = column(table, "energy")
        show(f"16 ions at {g} kHz: relative drift of the energy, largest entropy of the spins in bits, bond dimension", np.abs(energy / energy[0] - 1).max(), column(table, "S_spin_bits").max(), int(column(table, "chi_mps").max()))
    for n in (4, 16):
        for key in ("sz_edge", "sz_mid"):
            t6, z6 = select("hp_dynamics_n4_n16.csv", "t_us", key, n_sites=n, g_khz=6)
            show(f"harmonic approximation, {n} ions at 6 kHz, {key}: first time below -1 in us", t6[z6 < -1][0])
    show("harmonic approximation against exact, 4 ions at 1 kHz, two spins: largest difference",
         *(np.abs(in_time("hp_dynamics_n4_n16.csv", k, n_sites=4, g_khz=1)(t) - in_time("exact_dynamics_n4.csv", k, g_khz=1)(t)).max() for k in ("sz_edge", "sz_mid")))
    show("harmonic approximation: growth rates in 1/ms for 4 and 16 ions at 1 and 6 kHz", *(select("hp_dynamics_n4_n16.csv", "t_us", "max_real_eig", n_sites=n, g_khz=g)[1][0] for n in (4, 16) for g in (1, 6)))


def supplement():
    print("Fig. S2")
    published = np.array([r["frequency_mhz"] for r in read("mode_spectrum.csv") if r["kind"] == "calculated"])
    modes = read("mode_calibration_s2.csv")
    for key in ("s2_freq_2nd_mhz", "s2_freq_1st_mhz"):
        show(f"{key} minus published, in kHz", *(1e3 * (column(modes, key) - published)))
    show("modes of the six ions of Fig. 2 minus measured, in kHz", *column(modes, "qpt_n6_resid_khz"))

    print("Fig. S5")
    table = read("qpt_uniform_scaling.csv")
    best = lowest(table)
    for low, high in ((0, 0.901), (0.99, 1.001), (1.02, 1.031), (1.03, 1.061), (1.19, 1.61)):
        ratio = [c / np.interp(g, *select("published_ground_states.csv", "g_over_gc", "C_scaled", figure="S5d", n_ions=n)) for n in (2, 6, 8, 10, 16, 20, 24, 30) for g, c in curve(best, n, low=max(low, 0.4), high=high).T]
        show(f"variational over published, central ions, couplings from {low:g} to {high:g}: smallest and largest ratio", min(ratio), max(ratio))
    for name, chosen in (("lower energy", table), ("even parity from the start", [r for r in table if r["branch"] == "z2_sym"])):
        cross = crossings(lowest(chosen))
        show(f"crossings, central, {name}", *(f"{r['n_small']}-{r['n_large']}: {r['C_center']:.4f}" for r in cross))
        show(f"crossings, half chain, {name}", *(f"{r['n_small']}-{r['n_large']}: {r['C_half']:.4f}" for r in cross))
    show("projected state lower from", projected_lower_from(table))
    half_lines = {"published": (1.03, lambda n: select("published_ground_states.csv", "g_over_gc", "C_scaled", figure="S5a", n_ions=n)), "variational": (1.0324, lambda n: curve(best, n, "C_half_scaled"))}
    for name, (critical, line) in half_lines.items():
        spread = []
        for x in (-1, -0.5, 0, 0.5, 1):
            y = [np.interp(critical + x / n, *line(n)) for n in (16, 20, 24, 30)]
            spread.append(np.ptp(y) / np.mean(y))
        show(f"half chain, 16 to 30 ions, {name}: largest minus smallest value over their mean where N (g - g_c) is -1, -0.5, 0, 0.5, 1 with g_c = {critical}", *spread)
    four = {r["g_over_gc"]: r for r in read("exact_qpt_n2_n4.csv") if r["n_sites"] == 4}
    show("four uniform ions, variational over exact at 0.5, 0.8, 1.0, 1.04, 1.2, 1.4", *(four[g]["C_center_ngsmps"] / four[g]["C_center_fock"] for g in (0.5, 0.8, 1.0, 1.04, 1.2, 1.4)))
    check = {(r["max_bond"], r["seed"], r["g_over_gc"]): r for r in lowest(read("qpt_uniform_bond_check.csv"), "max_bond", "seed")}
    window = sorted({g for _, _, g in check})
    for key in ("C_center", "C_half"):
        show(f"30 ions, {key}: largest relative change with bond dimension 32, 48 and a second start", *(max(abs(check[*k, g][key] / check[24, 42, g][key] - 1) for g in window) for k in ((32, 42), (48, 42), (24, 7))))
    stopped = [(int(r["n_sites"]), r["g_over_gc"], int(r["iterations"])) for r in table if r["iterations"] > 200]
    show("points that needed more than 200 iterations", *stopped)

    print("Fig. S7")
    for n, peak in ((2, 5.4), (6, 5.2), (10, 5.18), (16, 5.06)):
        points = [r for r in read("measured_ramp.csv") if r["n_ions"] == n]
        ground = {s: select("adiabatic_quench_s7.csv", "g_khz", "sz_mean", n_sites=n, trap_shift_khz=s)[1][-1] for s in (0, -0.3, 0.3)}
        show(f"{n} ions: magnetization at the start, at the reversal with its error, at the end with its error", points[0]["sz_mean"], points[10]["sz_mean"], points[10]["error"], points[-1]["sz_mean"], points[-1]["error"])
        show(f"  ground state at {peak} kHz, and with a trap shift of -0.3 and 0.3 kHz; plotted reversal in kHz", *ground.values(), points[10]["g_khz"])
    show("two ions, exact evolution in the older table with its largest coupling of 5.4 kHz: at the reversal",
         next(r["sz_mean"] for r in read("adiabatic_quench_n2_fock.csv") if (r["trap_shift_khz"], r["t_us"], r["g_khz"]) == (0, 1000, 5.4)))
    two_ions = read("two_ions_evolution.csv")
    points = [r for r in read("measured_ramp.csv") if r["n_ions"] == 2]
    for name, chosen in [(f"exact, trap shift {s} kHz", {"run": "ramp", "trap_shift_khz": s}) for s in (0, -0.3, 0.3)] + [(f"coherence time {c} ms", {"run": "ramp with dephasing", "coherence_ms": c}) for c in (3, 1, 0.3)]:
        z = np.array([r["sz"] for r in two_ions if all(r[k] == v for k, v in chosen.items())])[::10]
        d = z - column(points, "sz_mean")
        show(f"two ions, {name}: at the reversal, at the end, mean absolute deviation on the way up and down, points within the error bars",
             z[10], z[-1], np.abs(d[:11]).mean(), np.abs(d[11:]).mean(), int((np.abs(d) <= column(points, "error")).sum()))

    print("Fig. S8")
    t = np.arange(0, 401, 2.0)
    for limit in (6, 8, 10):
        line = {k: in_time("published_dynamics.csv", k, figure="S8", cutoff=limit)(t) for k in ("sz_edge", "sz_mid")}
        same = {k: in_time("exact_dynamics_n4_cutoff_s8.csv", k, mode_basis="local", g_khz=6, n_cut=limit)(t) for k in line}
        shifted = {k: in_time("exact_dynamics_n4_larger_basis.csv", k, trap_shift_khz=0.7)(t) for k in line}
        show(f"at most {limit}: published S8 against our run with the same limit, mean and largest difference of the two spins", *(f(np.abs(line[k] - same[k])) for k in line for f in (np.mean, np.max)))
        show("  against the larger basis with a trap shift of 0.7 kHz", *(np.abs(line[k] - shifted[k]).mean() for k in line))
        for f, k in (("3d", "sz_edge"), ("3e", "sz_mid")):
            chosen = rows("exact", figure=f, g_khz=6)
            d = np.interp(column(chosen, "t_us"), t, line[k]) - column(chosen, "value")
            show(f"  against the experiment, {f}: mean absolute deviation, points within the error bars", np.abs(d).mean(), int((np.abs(d) <= column(chosen, "error")).sum()))

    print("Fig. S9")
    for name, k in (("exact_dynamics_n4_larger_basis.csv", {"trap_shift_khz": 0}), ("exact_dynamics_n4.csv", {"g_khz": 6}), ("td_ngsmps_n4.csv", {"g_khz": 6})):
        t, n = select(name, "t_us", "n_col_1", **k)
        show(f"mode 2, {name}: first peak, minimum, second peak, value at 393 us", n[t < 150].max(), n[(t > 150) & (t < 250)].min(), n[t > 250].max(), np.interp(393, t, n))


if __name__ == "__main__":
    parameters()
    ground_states()
    phonon_limit()
    evolution()
    supplement()
