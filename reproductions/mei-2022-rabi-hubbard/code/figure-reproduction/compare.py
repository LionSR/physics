"""One row for every measured point and every theory.

usage: compare.py

Reads the measured, published and calculated tables and writes comparison.csv. A prediction is `within` or `outside` the error bar
of the measurement. It is `inconclusive` if its numerical error is larger than the error bar or unknown, or if an input is ambiguous.
`low` and `high` are the smallest and the largest prediction when the trap frequency drifts by up to 0.3 kHz, where this was calculated.
"""
import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator

from common import GENERATED, read, write

DMRG_ERROR = 0.005  # relative error of the correlations with at most 24 phonons, see dmrg_ten_ions.csv
SPINS = {("3a", 2): "sz_edge", ("3d", 4): "sz_edge", ("3e", 4): "sz_mid", ("3h", 16): "sz_edge", ("3i", 16): "sz_mid"}
CACHE = {}


def select(name, x, y, **chosen):
    """Two columns of a table, sorted by the first, for the rows with the chosen values."""
    if name not in CACHE:
        CACHE[name] = read(name)
    rows = CACHE[name]
    return np.array(sorted((r[x], r[y]) for r in rows if all(r[k] == v for k, v in chosen.items()))).T


def in_time(name, y, **chosen):
    """A curve through the values at every second microsecond."""
    t, v = select(name, "t_us", y, **chosen)
    good = np.isfinite(v)
    return CubicSpline(t[good], v[good])


def at(curve, x):
    """Value of a table at one of its couplings, which agree with the measured ones within 0.001 kHz."""
    k = np.argmin(abs(curve[0] - x))
    assert abs(curve[0][k] - x) < 1e-3
    return curve[1][k]


def add(rows, point, theory, prediction, numerical=0.0, reason="", band=()):
    residual = float(prediction) - point["value"]
    if not reason and not numerical <= point["error"]:
        reason = "not converged" if np.isfinite(numerical) else "convergence unknown"
    finding = "inconclusive" if reason else "within" if abs(residual) <= point["error"] else "outside"
    low, high = (float(f([prediction, *band])) if len(band) else np.nan for f in (min, max))
    rows.append({**point, "theory": theory, "prediction": float(prediction), "residual": residual, "numerical_error": float(numerical),
                 "low": low, "high": high, "finding": finding, "reason": reason})


def variational_ten_ions(d):
    """The variational correlation at distance `d` for the lowest mode at 1.7, 2.0 and 2.3 kHz."""
    return [select("variational_ten_ions.csv", "g_khz", f"C_d{d}", trap_shift_khz=s) for s in sorted({r["trap_shift_khz"] for r in read("variational_ten_ions.csv")})]


def dmrg_ten_ions(pair, cutoff=24):
    """The DMRG correlation of a pair of ten ions with at most `cutoff` phonons per ion, in the run that the figures use."""
    return select("dmrg_ten_ions.csv", "g_khz", "correlation", pair=pair, cutoff=cutoff, max_bond=30, seed=1)


def ten_ions(points):
    """Figs. 2(a) to 2(e): three calculations at the measured couplings and the parameters of the paper."""
    rows = []
    for d, figure in enumerate(("2a", "2b", "2c", "2d", "2e"), start=1):
        low, middle, high = variational_ten_ions(d)
        band = [PchipInterpolator(*select("published_ground_states.csv", "g_khz", "C", figure=figure, curve=c)) for c in ("low", "high")]
        curves = {"dmrg": dmrg_ten_ions(d),
                  "published": select("published_ground_states.csv", "g_khz", "C", figure=figure, curve="nominal"), "variational": middle}
        for p in points:
            if p["figure"] == figure:
                g = p["g_khz"]
                prediction = {theory: at(curve, g) for theory, curve in curves.items()}
                for theory, value in prediction.items():
                    drift = [f(g) for f in band] if theory == "published" else [at(low, g), at(high, g)]
                    add(rows, p, theory, value, max(DMRG_ERROR * value, abs(value - prediction["dmrg"])), band=drift)
    return rows


def relative_errors():
    """Relative errors of the published and of the variational calculation for neighbours in ten ions, against the ratio g / g_c."""
    critical = read("dmrg_ten_ions.csv")[0]["gc_mf_khz"]
    dmrg = dmrg_ten_ions(1)
    curves = {"published": select("published_ground_states.csv", "g_khz", "C", figure="2a", curve="nominal"), "variational": variational_ten_ions(1)[1]}
    return {theory: np.array([(g / critical, abs(c / at(dmrg, g) - 1)) for g, c in curve.T]).T for theory, curve in curves.items()}


def ramp_up(shift, run="ramp", **chosen):
    """Correlation of two ions while the coupling is ramped up, against the ratio g / g_c."""
    unit = read("two_ions.csv")[0]  # any row gives the critical coupling
    chosen = {"run": run, "trap_shift_khz": shift, **chosen}
    g, c = np.array([(r["g_khz"], r["C"]) for r in read("two_ions_evolution.csv") if r["t_us"] <= 1000 and all(r[k] == v for k, v in chosen.items())]).T
    return g * unit["g_over_gc"] / unit["g_khz"], c


def chain_lengths(points):
    """Fig. 2(f) without the ten ions, which are those of Fig. 2(a). The couplings are ratios to the critical coupling of the mean field."""
    rows, error = [], relative_errors()
    two = {name: PchipInterpolator(*select("two_ions.csv", "g_over_gc", name)) for name in ("C", "C_minus", "C_plus")}
    ramps = [ramp_up(shift) for shift in (0, -0.3, 0.3)]
    for p in points:
        if p["figure"] != "2f" or p["n_ions"] == 10:
            continue
        n, ratio = p["n_ions"], p["g_over_gc"]
        scale, reason = n**0.25, "couplings differ between two figures" if n == 14 else ""
        published = np.interp(ratio, *select("published_ground_states.csv", "g_over_gc", "C_scaled", figure="2f", n_ions=n))
        variational, *drift = (PchipInterpolator(*select("qpt_exp_sizes_bands.csv", "g_over_gc", "C_center_scaled", n_sites=n, trap_shift_khz=s))(ratio) for s in (0, -0.3, 0.3))
        if n == 2:
            exact = scale * two["C"](ratio)
            along, *others = (scale * np.interp(ratio, *r) for r in ramps)
            add(rows, p, "exact", exact, band=[scale * two[c](ratio) for c in ("C_minus", "C_plus")])
            add(rows, p, "ramp", along, band=others)
            add(rows, p, "published", published, abs(published - exact))
            add(rows, p, "variational", variational, abs(variational - exact), band=drift)
        else:
            add(rows, p, "published", published, published * np.interp(ratio, *error["published"]), reason)
            add(rows, p, "variational", variational, variational * np.interp(ratio, *error["variational"]), reason, drift)
    return rows


def dynamics(points):
    """Fig. 3: magnetization of one ion after the coupling is switched on."""
    rows = []
    for (figure, n), column in SPINS.items():
        for g in sorted({p["g_khz"] for p in points if p["figure"] == figure}):
            curves = {"variational": in_time(f"td_ngsmps_n{n}.csv", column, g_khz=g)}
            if n > 2:
                curves["harmonic"] = in_time("hp_dynamics_n4_n16.csv", column, g_khz=g, n_sites=n)
            if n < 16:
                curves = {"exact": in_time(f"exact_dynamics_n{n}.csv", column, g_khz=g), "published": in_time("published_dynamics.csv", column, figure="3a-c" if n == 2 else "3d-g", g_khz=g), **curves}
            smaller, drift = curves.get("exact"), []
            if (n, g) == (4, 6):
                curves["exact"], *drift = (in_time("exact_dynamics_n4_larger_basis.csv", column, trap_shift_khz=s) for s in (0, -0.3, 0.3))
            if (n, g) == (2, 7):
                drift = [in_time("two_ions_evolution.csv", "sz", run="switched on", trap_shift_khz=s) for s in (-0.3, 0.3)]
            for p in points:
                if (p["figure"], p["g_khz"]) != (figure, g):
                    continue
                t = p["t_us"]
                for theory, curve in curves.items():
                    if theory == "harmonic":  # its linear equations are solved exactly, so its error is that of the approximation
                        numerical = 0
                    elif theory == "exact":
                        numerical = abs(smaller(t) - curve(t))
                    elif n < 16:
                        numerical = abs(curve(t) - curves["exact"](t))
                    else:  # no exact result exists for 16 ions, but at weak coupling the harmonic approximation is accurate
                        numerical = abs(curve(t) - curves["harmonic"](t)) if g == 1 else np.nan
                    add(rows, p, theory, curve(t), numerical, band=[f(t) for f in drift] if theory == "exact" else ())
    return rows


def main():
    points = read("measured.csv")
    rows = ten_ions(points) + chain_lengths(points) + dynamics(points)
    write(GENERATED / "comparison.csv", [{k: "" if v != v else v for k, v in r.items()} for r in rows])
    print("wrote comparison.csv,", len(rows), "rows")


if __name__ == "__main__":
    main()
