"""Print the numbers of the supplementary files from the tables in data/.

usage: checks.py
"""
import numpy as np

from common import read
from compare import (COLUMNS, FIRST, GROUPS, HALVES, INDIVIDUAL, MEASUREMENTS, MODELS, PRINTED, SECOND, START, TIMES, angle, chi_square, deviation, errors, fitted,
                     in_error_bars, inside, measured, rms, select, traces)

WINDOWS = {"1.25 to 1.75 ms": (TIMES > 1.2) & (TIMES < 1.8), "2 to 2.75 ms": (TIMES > 1.9) & (TIMES < 2.8), "3 to 4 ms": TIMES > 2.9}
VARIANTS = {"half the time step": (4, 128, 6), "bond dimension 8": (8, 64, 6), "10 Krylov vectors": (4, 64, 10)}
"""Bond dimension, time steps and Krylov vectors of the runs that repeat the last time for individual couplings."""
CRYSTAL = "individual/{}_{}_b4_s6_k6_n13_dt0.375.csv"


def mean_spin(calculated):
    print("Mean absolute deviation of the spin components, points within the error bar (of 51), chi-square, last values, deviation of the running averages")
    for a, experiment in measured().items():
        print(f"  experiment from -{a}: error bars", np.round(np.median(errors()[a], axis=0), 3), "last values", np.round(experiment[-1], 3),
              f"chi-square at time zero for the ideal initial state {start(a):.0f}")
        for (model, inputs, initial), trace in calculated.items():
            if initial == a:
                parts = deviation(trace, a)[:3]
                print(f"  {MODELS[model]}, {inputs}, from -{a}: {np.round(parts, 3)}, mean {parts.mean():.3f} or {in_error_bars(trace, a):.1f} error bars, "
                      f"{inside(trace, a)} points, chi-square {chi_square(trace, a):.0f}, {np.round(trace[-1, :3], 3)}, "
                      f"running averages {abs(running(trace) - running(experiment)).mean():.3f}")


def start(a):
    """Contribution of time zero to chi-square, which only depends on the preparation and the detection."""
    ideal = np.array([-1.0 * (a == p) for p in "xyz"])
    return np.sum(((measured()[a][0, :3] - ideal) / errors()[a][0]) ** 2)


def running(trace):
    """Averages of the spin components over all times up to the present one, as in Figs. 1(e, f)."""
    return np.cumsum(trace[:, :3], axis=0) / np.arange(1, 18)[:, None]


def total_spin(calculated):
    print("Total spin: mean absolute deviation, mean of calculated minus measured value in three windows, last value")
    for (model, inputs, a), trace in calculated.items():
        if inputs != "published":
            difference = (trace - measured()[a])[:, 3]
            parts = ", ".join(f"{difference[when].mean():+.3f} ({name})" for name, when in WINDOWS.items())
            print(f"  {MODELS[model]}, {inputs}, from -{a}: {abs(difference).mean():.3f}, {parts}, {trace[-1, 3]:.3f}")


def crossing(values):
    """Time after 0.9 ms at which a component changes from negative to positive values, by linear interpolation."""
    k = np.flatnonzero((values[:-1] < 0) & (values[1:] >= 0) & (TIMES[1:] > 0.9))[0]
    return TIMES[k] + 0.25 * values[k] / (values[k] - values[k + 1])


def crossings(calculated):
    """The same for the three components that change sign between 1 and 3 ms: measured with its error, and by model and inputs."""
    out = {}
    for a, p in (("x", "x"), ("x", "y"), ("y", "y")):
        k = COLUMNS.index(p)
        values = measured()[a][:, k]
        shifts = [crossing(values + shift) - crossing(values) for shift in np.diag(errors()[a][:, k])]
        out[a, p] = crossing(values), np.linalg.norm(shifts), {(m, i): crossing(t[:, k]) for (m, i, initial), t in calculated.items() if initial == a}
    return out


def halves(inputs):
    """For two groups: angle in degrees between the mean spins of the halves, and the total spin that follows from these mean spins."""
    rows, out = read("explicit.csv"), {}
    for a in "xy":
        parts = select(rows, HALVES, inputs=inputs, groups=2, initial=a)
        # <(S_1 + S_2)^2> of two spins of length 15 from their mean directions, over its largest value 30 * 31.
        out[a] = angle(parts), (2 * 15 * 16 + 2 * 15**2 * np.sum(parts[:, :3] * parts[:, 3:], axis=1)) / 930
    return out


def published_curves(calculated):
    """Root mean square and largest distance from the published curves, by model, inputs and initial state."""
    out = {}
    for (model, inputs, a), trace in calculated.items():
        if model in GROUPS and inputs != "published":
            distance = (trace - calculated[model, "published", a])[:, :3]
            out[model, inputs, a] = rms(distance), abs(distance).max()
    return out


def oscillator(calculated):
    """Largest changes of the spin components and of the total spin when the oscillator is explicit, and the root mean squares."""
    out = {}
    for model in GROUPS:
        for a in "xy":
            change = calculated[model, "printed", a] - calculated[model, "exact", a]
            out[model, a] = abs(change[:, :3]).max(), abs(change[:, 3]).max(), rms(change[:, :3]), rms(change[:, 3])
    return out


def endpoint(calculated):
    """Largest difference between the two programs with an explicit oscillator, for two groups from -y at 4 ms."""
    last = read("fock.csv")[-1]
    return max(abs(last[k] - calculated["two", "exact", "y"][-1, i]) for i, k in enumerate(COLUMNS))


def sites(calculated):
    """Largest differences between one site for every ion and the exact solution, for the couplings of two and three groups."""
    out = {}
    for model in ("two", "three"):
        for a in "xy":
            change = select(read(INDIVIDUAL.format(model, a))) - calculated[model, "exact", a]
            out[model, a] = abs(change[:, :3]).max(), abs(change[:, 3]).max()
    return out


def individual_settings():
    """Total spin at 4 ms from -y without phases, for the settings of the traces and for finer ones."""
    out = {"traces": read(INDIVIDUAL.format("zero", "y"))[-1]["s2"]}
    for name, (bond, steps, krylov) in VARIANTS.items():
        out[name] = read(f"individual/zero_y_b{bond}_s{steps}_k{krylov}_n2_dt4.csv")[-1]["s2"]
    return out


def detunings():
    """Chi-square of the released curves of three groups, by initial state and detuning in kHz."""
    rows = read("detunings.csv")
    return {(a, d): chi_square(select(rows, ("x", "y", "z"), initial=a, detuning_khz=d), a) for a in "xy" for d in (0.4, 0.5, 0.6)}


def couplings():
    """Means and standard deviations of the groups as read from the image, and the readings of all ions with their sensitivity."""
    ions = read("calibration60.csv")
    g = np.array([r["g_khz"] for r in ions])
    means, spreads = {"equal": [g.mean()]}, {"equal": [g.std()]}
    for model in ("two", "three"):
        label = np.array([r[f"group{GROUPS[model]}"] for r in ions])
        means[model], spreads[model] = zip(*[(g[label == k].mean(), g[label == k].std()) for k in range(1, GROUPS[model] + 1)])
    return g, means, spreads, np.array([r["window_sensitivity_khz"] for r in ions])


def crystal_inputs():
    """200 ions: magnitude, phase and standard deviation of the complex coupling in the image, for both vibrations of the paper."""
    ions = read("map200.csv")
    for vector, mean in (("com_vector", 0.13), ("third_vector", 0.25)):  # printed means of the magnitude in kHz
        g = np.array([r["light_shift_khz"] * r[vector] * np.exp(1j * r["phase_from_colorbar_rad"]) for r in ions])
        g *= mean / abs(g).mean()
        yield abs(g.mean()), np.angle(g.mean()), g.std()


def crystal():
    """200 ions: measured and calculated mean spin and total spin at 13 times, by sign of the phases and start of the calculation.
    For a start along +y all measured spin components have the opposite sign."""
    rows, out = read("crystal200.csv"), {}
    for start, sign in (("x", 1), ("y", 1), ("plus_y", -1)):
        experiment = select(rows, initial=start[-1]) * [sign, sign, sign, 1]
        for name, pattern in (("phases as drawn", "map200"), ("opposite phases", "map200_opposite")):
            out[name, start] = experiment, select(read(CRYSTAL.format(pattern, start)))
    return out


def rounding():
    """Largest change of the mean spin and of the total spin if a printed input changes by half of its last digit, by input and initial state."""
    out = {}
    for r in read("rounding.csv"):
        key = r["input"], r["initial"]
        out[key] = np.maximum(out.get(key, 0), (r["largest_change_spin"], r["largest_change_s2"]))
    return out


def first_turn(trace):
    """Angle in rad by which spins that start along y turn around x in the first half millisecond."""
    angles = np.arctan2(trace[:, 2], abs(trace[:, 1]))
    return abs(angles[TIMES == 0.5] - angles[0])[0]


def turn(starts):
    """The same in the experiment. `starts` are the initial states of one measurement, and the second of them is the one along y."""
    return first_turn(measured(starts)[starts[1]])


def second_measurement():
    calculated = traces(SECOND)
    print("Second measurement: mean deviation of the mean spin in error bars, chi-square, mean deviation of the total spin, last total spin")
    for a, experiment in measured(SECOND).items():
        print(f"  experiment from {START[a]}: error bars", np.round(np.median(errors(SECOND)[a], axis=0), 3), "last values", np.round(experiment[-1], 3))
        for (model, inputs, initial), trace in calculated.items():
            if initial == a and inputs in ("exact", "printed", "zero", "curves"):
                print(f"  {MODELS[model]}, {inputs}, from {START[a]}: {in_error_bars(trace, a):.1f}, {chi_square(trace, a):.0f}, {deviation(trace, a)[3]:.3f}, {trace[-1, 3]:.3f}")
    print("Angle around x of the spins that start along y after 0.5 ms, in rad:", ", ".join(f"{turn(starts):.3f}" for starts in (FIRST, SECOND)))
    print("Two groups, a printed input changed by half of its last digit: largest change of the mean spin and of the total spin")
    for (name, a), (spin, total) in rounding().items():
        print(f"  {name}, from {START[a]}: {spin:.2f}, {total:.2f}")


def adjusted_inputs():
    print("First 0.75 ms: field and factor of the couplings with their errors, chi-square")
    for r in read("early.csv"):
        print(f"  {r['measurement']} measurement, reversed components {r['reversed']}, start along {r['axes']}, detuning {r['detuning_khz']} kHz: "
              f"{1000 * r['field_khz']:.1f} Hz ({1000 * r['field_error']:.1f}), {r['coupling_factor']:.3f} ({r['factor_error']:.3f}), {r['chi2']:.0f}")
    print("Individual couplings with adjusted inputs: inputs, then for both initial states the mean deviation of the mean spin in error bars and of the total spin, "
          "the mean difference of the total spin from 3 ms on, the points within the error bars, and the angle between the two halves at 4 ms")
    curves, half_curves = fitted(), fitted(HALVES)
    for r in read("fits.csv"):
        parts = []
        for a in MEASUREMENTS[r["measurement"]]:
            trace = curves[r["phases"], r["fit"], a]
            parts.append(f"from {START[a]} {in_error_bars(trace, a):.1f}, {deviation(trace, a)[3]:.3f}, {(trace - measured([a])[a])[WINDOWS['3 to 4 ms'], 3].mean():+.3f}, "
                         f"{inside(trace, a)}, {angle(half_curves[r['phases'], r['fit'], a])[-1]:.0f}")
        print(f"  {r['measurement']}, phases {r['phases']:+.0f}, {r['fit']}: field {1000 * r['field_khz']:.1f} Hz, factor {r['coupling_factor']:.2f}, detuning {r['detuning_khz']:.2f} kHz, "
              f"differences {r['spread_factor']:.2f}, widths {r['field_width']:.2f}, {r['coupling_width']:.2f}, {r['detuning_width_khz']:.2f} kHz; " + "; ".join(parts))


def main():
    np.set_printoptions(linewidth=200)
    calculated = traces()
    mean_spin(calculated)
    total_spin(calculated)
    print("Time in ms at which a component changes sign")
    for (a, p), (experiment, error, models) in crossings(calculated).items():
        ranges = [[t for (m, _), t in models.items() if m == model] for model in MODELS]
        print(f"  {p} from -{a}: measured {experiment:.2f} with error {error:.2f}, "
              + ", ".join(f"{name} {min(times):.2f} to {max(times):.2f}" for name, times in zip(MODELS.values(), ranges)))
    for inputs in ("printed", "curves"):
        for a, (angles, total) in halves(inputs).items():
            print(f"Two halves, {inputs}, from -{a}: angle between their mean spins at 4 ms {angles[-1]:.0f} degrees, total spin from "
                  f"the mean spins {total[-1]:.3f}, largest difference from the total spin {abs(total - calculated['two', 'exact' if inputs == 'printed' else inputs, a][:, 3]).max():.3f}")
    print("Distance from the published curves: root mean square and largest")
    for (model, inputs, a), (mean, largest) in published_curves(calculated).items():
        print(f"  {MODELS[model]}, {inputs}, from -{a}: {mean:.4f}, {largest:.4f}")
    print("Gaussian minus explicit oscillator: largest change of the spin components and of the total spin, root mean squares")
    for (model, a), values in oscillator(calculated).items():
        change = abs(calculated[model, "printed", a] - calculated[model, "exact", a]).max(axis=1)
        print(f"  {MODELS[model]}, from -{a}:", ", ".join(f"{v:.3f}" for v in values), f"first above 0.01 at {TIMES[np.argmax(change > 0.01)]:g} ms")
    print(f"Two programs with an explicit oscillator, two groups from -y at 4 ms: largest difference {endpoint(calculated):.1e}")
    for r in read("fock.csv"):
        print(f"  {r['levels']:.0f} levels: total spin {r['s2']:.6f}")
    print("Other settings of the Gaussian oscillator: largest changes of the three components and of the total spin")
    for r in read("checks.csv"):
        print(f"  {r['clusters']:.0f} group(s), from -{r['initial']}, {r['steps']:.0f} steps, bond {r['bond']:.0f}, {1000 * r['field_khz']:.0f} Hz: "
              + ", ".join(f"{r[k]:.1e}" for k in ("max_dx", "max_dy", "max_dz", "max_ds2")))
    print("One site for every ion minus exact solution for groups: largest change of the spin components and of the total spin")
    for (model, a), values in sites(calculated).items():
        print(f"  {MODELS[model]}, from -{a}:", ", ".join(f"{v:.3f}" for v in values))
    print("Individual couplings without phases, total spin at 4 ms from -y:", {k: round(v, 4) for k, v in individual_settings().items()})
    print("Released curves of three groups, chi-square by detuning in kHz:", {k: round(v) for k, v in detunings().items()})
    g, means, spreads, reading = couplings()
    print(f"Couplings in kHz: {g.min():.3f} to {g.max():.3f}, change with the sampled window {np.median(reading):.4f} (median), {reading.max():.4f} (largest)")
    for model, values in means.items():
        print(f"  {MODELS[model]}: read {np.round(values, 3)}, printed {PRINTED[model]}, standard deviation in the groups {np.round(spreads[model], 3)}")
    for name, (size, phase, spread) in zip(("center of mass", "third highest"), crystal_inputs()):
        print(f"200 ions, {name}: mean of the complex coupling {size:.3f} kHz with phase {phase:+.2f} rad, standard deviation {spread:.3f} kHz")
    print("200 ions from -y at 4 ms: total spin", ", ".join(f"{read(f'individual/map200_y_b{b}_s64_k6_n2_dt4.csv')[-1]['s2']:.4f} for bond dimension {b}" for b in (4, 6)))
    print("  measured:", ", ".join(f"{r['s2']:.3f} with error {r['se_s2']:.3f} at {r['time_ms']:g} ms from -{r['initial']}" for r in read("crystal200.csv")
                                 if r["time_ms"] in ((0,) if r["initial"] == "x" else (0, 3.75, 4.125))))
    for (name, start), (experiment, trace) in crystal().items():
        print(f"  {name}, from {START[start]}: largest magnitudes of the spin components {np.round(abs(experiment[:, :3]).max(axis=0), 3)} (measured) and "
              f"{np.round(abs(trace[:, :3]).max(axis=0), 3)}, mean absolute deviations with the total spin {np.round(abs(trace - experiment).mean(axis=0), 3)}")
    second_measurement()
    adjusted_inputs()


if __name__ == "__main__":
    main()
