"""Two ions from scratch: distances, exact ground state and exact evolution, with NumPy and SciPy only.

usage: two_ions.py

Compares its results with the tables of code/src/, with which it shares no code, and writes three tables:

    two_ions.csv            correlation of the ground state for the two ions of Fig. 2(f), also after a shift of the trap frequency by
                            -0.3 and 0.3 kHz (`C_minus`, `C_plus`).
    two_ions_published.csv  the published line for two ions, which has one vertex for every 0.2 kHz, next to the ground state with the
                            lowest mode at 2 kHz and at most ten phonons per ion. The line is drawn one step of 0.2 kHz too far to the left.
    two_ions_evolution.csv  magnetization and correlation along the ramp of Fig. S7(a), up and down, for three trap frequencies and with
                            dephasing of the motion, and the magnetization after the coupling of 7 kHz is switched on as in Fig. 3(a).
"""
import numpy as np
from scipy.constants import atomic_mass, e, epsilon_0, pi
from scipy.sparse import csc_matrix, diags, identity, kron
from scipy.sparse.linalg import eigsh, expm_multiply

from common import GENERATED, read, write

COULOMB = e**2 / (4 * pi * epsilon_0 * 170.936 * atomic_mass)  # for ytterbium-171, in m^3/s^2
SX, SY, SZ = csc_matrix([[0.0, 1.0], [1.0, 0.0]]), csc_matrix([[0, -1j], [1j, 0]]), diags([1.0, -1.0])
DRIFT = (-0.3, 0.0, 0.3)  # shifts of the trap frequency in kHz
STEP = 0.2  # distance in kHz between the vertices of the published line for two ions
COHERENCE = (3.0, 1.0, 0.3)  # coherence times of the motion in ms. The authors measured 3 ms for a single ion.


def chain(distance_um, trap_mhz, blue_khz, red_khz):
    """Spin frequency, frequency of the phonon of one ion and hopping in kHz, from the distance, the trap and the two detunings of the lasers."""
    relative_mhz = np.sqrt(trap_mhz**2 - 2 * COULOMB / (distance_um * 1e-6) ** 3 / (2 * pi * 1e6) ** 2)
    common = (blue_khz - red_khz) / 2  # both ions move together
    relative = common - 1e3 * (trap_mhz - relative_mhz)
    return (blue_khz + red_khz) / 2, (common + relative) / 2, (common - relative) / 2


def operators(levels):
    """Operators of one ion: its spin and at most levels - 1 phonons."""
    lower, one, two = diags(np.sqrt(np.arange(1, levels)), 1), identity(levels), identity(2)
    return {"sx": kron(SX, one), "sy": kron(SY, one), "sz": kron(SZ, one), "a": kron(two, lower), "n": kron(two, lower.T @ lower), "sx x": kron(SX, lower + lower.T), "one": identity(2 * levels)}


def both(first, second):
    return kron(first, second, format="csc")


def hamiltonian(parameters, g, levels):
    spin, phonon, hopping = parameters
    o = operators(levels)
    local = spin / 2 * o["sz"] + phonon * o["n"] + g * o["sx x"]
    return both(local, o["one"]) + both(o["one"], local) + hopping * (both(o["a"].T, o["a"]) + both(o["a"], o["a"].T)), o


def ground_state(parameters, g, levels=44):
    """Correlation |<sx sx>| of the ground state, which has even parity, the weight of its last phonon level, and |<sx sx> - <sy sy>|."""
    h, o = hamiltonian(parameters, g, levels)
    parity = diags(np.kron([1, -1], (-1.0) ** np.arange(levels)))
    start = np.zeros(h.shape[0])
    start[levels * (2 * levels) + levels] = 1  # both spins down, no phonons
    _, v = eigsh(h - 0.05 * both(parity, parity), k=1, which="SA", v0=start, tol=1e-12)
    v = v[:, 0]
    last = np.kron(np.ones(2), np.arange(levels) == levels - 1)
    along_x, along_y = (v @ (both(o[s], o[s]).real @ v) for s in ("sx", "sy"))
    return abs(along_x), float((v**2) @ np.kron(last, np.ones(2 * levels))), abs(along_x - along_y)


def evolution(parameters, g, times_us, levels=16):
    """Magnetization, phonon number and entanglement entropy of one ion after a start with both spins up and no phonons."""
    h, o = hamiltonian(parameters, g, levels)
    energy, u = np.linalg.eigh(h.toarray())
    psi = u @ (np.exp(-2j * pi * np.outer(energy, times_us * 1e-3)) * u[0][:, None])  # the first basis state is the initial state
    psi = psi.T.reshape(len(times_us), 2 * levels, 2 * levels)
    weights = np.abs(psi) ** 2
    schmidt = np.linalg.svd(psi, compute_uv=False) ** 2
    return {"sz_edge": weights.sum(2) @ o["sz"].diagonal(), "n_loc_edge": weights.sum(2) @ o["n"].diagonal(),
            "S_bits": -np.sum(schmidt * np.log2(np.maximum(schmidt, 1e-300)), axis=1)}


def modes(parameters, levels):
    """Operators in the basis of the two collective modes, for states with even parity, and the state with both spins down and no phonons."""
    spin, phonon, hopping = parameters
    a, b = (diags(np.sqrt(np.arange(1, m)), 1) for m in levels)
    one, two = (identity(m) for m in levels)
    first, second, z = kron(SX, identity(2)), kron(identity(2), SX), kron(SZ, identity(2)) + kron(identity(2), SZ)
    first_y, second_y = kron(SY, identity(2)), kron(identity(2), SY)

    def product(s, p, q):
        return kron(kron(s, p), q, format="csr")

    phonons = product(identity(4), a.T @ a, two), product(identity(4), one, b.T @ b)
    spins = product(z, one, two)
    everything = {"fixed": spin / 2 * spins + (phonon - hopping) * phonons[0] + (phonon + hopping) * phonons[1],
                  "coupled": (product(first - second, a + a.T, two) + product(first + second, one, b + b.T)) / np.sqrt(2),
                  "magnetization": spins / 2, "correlation": product(first @ second, one, two), "phonons": phonons[0] + phonons[1],
                  "along y": product((first_y @ second_y).real, one, two), "x and y": product(first @ second_y + first_y @ second, one, two)}
    even = np.flatnonzero(np.rint(spins.diagonal() / 2 + everything["phonons"].diagonal() + 1) % 2 == 0)
    return {name: o[even][:, even] for name, o in everything.items()}, int(np.flatnonzero(even == 3 * levels[0] * levels[1])[0])


def ramp(parameters, couplings, step_ms, levels=(48, 8)):
    """Mean magnetization, |<sx sx>| and the amplitude that the paper measures after every step of constant coupling, from both spins down and no phonons.

    The paper turns the measured direction from x to y. The correlation then oscillates with this amplitude, which is |<sx sx>| only if
    there are no correlations along y.
    """
    o, start = modes(parameters, levels)
    psi = np.zeros(o["fixed"].shape[0], complex)
    psi[start] = 1
    values = [(-1.0, 0.0, 0.0)]
    for g in couplings:
        psi = expm_multiply(-2j * pi * step_ms * (o["fixed"] + g * o["coupled"]), psi)
        z, xx, yy, xy = (np.vdot(psi, o[name] @ psi).real for name in ("magnetization", "correlation", "along y", "x and y"))
        values.append((z, abs(xx), np.hypot(xx - yy, xy)))
    return np.array(values).T


def dephased_ramp(parameters, couplings, step_ms, coherence_ms, levels=(64, 3)):
    """Magnetization and |<sx sx>| with random fluctuations of the trap frequency. They reduce the coherence between n and m phonons by exp(-(n - m)^2 t / T)."""
    o, start = modes(parameters, levels)
    o = {name: v.toarray() for name, v in o.items()}
    n = np.diag(o["phonons"])
    loss = np.exp(-((n[:, None] - n) ** 2) * step_ms / coherence_ms)
    rho = np.zeros(o["fixed"].shape, complex)
    rho[start, start] = 1
    values = [(-1.0, 0.0)]
    for g in couplings:
        energy, u = np.linalg.eigh(o["fixed"] + g * o["coupled"])
        step = (u * np.exp(-2j * pi * step_ms * energy)) @ u.T
        rho = step @ rho @ step.conj().T * loss
        values.append((np.sum(rho * o["magnetization"]).real, abs(np.sum(rho * o["correlation"]).real)))
    return np.array(values).T


def path(peak, steps):
    """The ramp of the paper with a time constant of 1 ms: up in 1 ms and, according to Fig. S7, down by the same amounts in the same order."""
    def rise(t):
        return peak * (1 - np.exp(-t)) / (1 - np.exp(-1))

    middle, end = rise((np.arange(steps) + 0.5) / steps), rise(np.arange(steps + 1) / steps)
    return np.r_[middle, peak - middle], np.r_[end, peak - end[1:]]


def published_line(spin, hopping):
    """Where does the published line for two ions belong? Compares its vertices with ground states that are 0, 1 and 2 steps of 0.2 kHz further on."""
    x, c = np.array(sorted((r["g_over_gc"], r["C"]) for r in read("published_ground_states.csv") if r["figure"] == "2f" and r["n_ions"] == 2)).T
    x, c = x[:-1], c[:-1]  # the edge of the figure cuts off the end of the line
    step = np.rint(x / np.median(np.diff(x)))
    spacing = x @ step / (step @ step)
    print(f"published line of two ions: {len(step)} vertices at multiples of {spacing:.4f} within {np.abs(x - spacing * step).max():.1e}, which is {STEP} kHz for a critical coupling of {STEP / spacing:.3f} kHz")

    def ours(moved, limit, lowest=2.0):
        return np.array([ground_state((spin, lowest + hopping, hopping), STEP * k, limit + 1)[0] if k else 0.0 for k in step + moved])

    for moved, limit in ((0, 10), (1, 9), (1, 10), (1, 11), (1, 43), (2, 10)):
        print(f"  largest difference from the ground state {moved} steps further on with at most {limit} phonons per ion: {np.abs(ours(moved, limit) - c).max():.4f}")
    print(f"  the same 1 step further on with at most 10 phonons per ion and the lowest mode at 2.003 kHz: {np.abs(ours(1, 10, 2.003) - c).max():.4f}")
    columns = {"g_over_gc": x, "g_khz": np.round(STEP * step, 1), "C_published": c, "C": ours(0, 10), "C_next": ours(1, 10)}
    write(GENERATED / "two_ions_published.csv", [dict(zip(columns, map(float, row))) for row in zip(*columns.values())])


def compare(name, new, old):
    print(f"largest difference from {name}: " + ", ".join(f"{k} {np.abs(v - [r[k] for r in old]).max():.1e}" for k, v in new.items()))


def main():
    slow = chain(5.262, 2.4577, 88.0, -32.5)
    spin, phonon, hopping = slow
    critical = np.sqrt(spin * (phonon - hopping)) / 2  # of the mean field, from the lowest mode
    print(f"Fig. 2(f): spin {spin:.3f}, modes {phonon - hopping:.4f} and {phonon + hopping:.3f}, critical coupling of the mean field {critical:.4f} kHz")
    stored = [r for r in read("exact_qpt_n2_n4.csv") if r["n_sites"] == 2]
    lowest = 4 * (stored[0]["g_khz"] / stored[0]["g_over_gc"]) ** 2 / spin  # to second order in the coupling between the ions
    for name, mode in (("this lowest mode", phonon - hopping), (f"the lowest mode of the main program, {lowest:.4f} kHz", lowest)):
        same = spin, (phonon + hopping + mode) / 2, (phonon + hopping - mode) / 2
        worst = max((abs(ground_state(same, r["g_khz"])[0] / r["C_center_fock"] - 1), r["g_over_gc"]) for r in stored)
        print(f"largest relative difference from exact_qpt_n2_n4.csv with {name}: {worst[0]:.1e} at {worst[1]:g} times the critical coupling")
    measured = [r["g_over_gc"] for r in read("measured.csv") if r["figure"] == "2f" and r["n_ions"] == 2]
    rows, last, turned = [], [], []
    for ratio in sorted({*measured, *np.round(np.arange(0.2, 1.701, 0.05), 2)}):
        g = ratio * critical
        results = {name: ground_state((spin, phonon + shift, hopping), g) for name, shift in (("C", 0), ("C_minus", -0.3), ("C_plus", 0.3))}
        rows.append({"g_over_gc": float(ratio), "g_khz": float(g), **{name: float(c) for name, (c, *_) in results.items()}})
        last.append(max(weight for _, weight, _ in results.values()))
        turned.append(abs(results["C"][2] - results["C"][0]))
    print(f"largest weight of the last phonon level: {max(last):.1e}")
    print(f"amplitude that the paper measures, largest difference from |<sx sx>| in the ground state: {max(turned):.1e}")
    write(GENERATED / "two_ions.csv", rows)
    published_line(spin, hopping)

    sudden = chain(5.266, 2.4422, 31.25, -27.25)
    print(f"Fig. 3: spin {sudden[0]:.3f}, modes {sudden[1] - sudden[2]:.3f} and {sudden[1] + sudden[2]:.3f} kHz")
    for g in (2.0, 7.0):
        old = [r for r in read("exact_dynamics_n2.csv") if r["g_khz"] == g]
        compare(f"exact_dynamics_n2.csv at {g:g} kHz", evolution(sudden, g, np.array([r["t_us"] for r in old])), old)
    points = [r for r in read("measured.csv") if r["figure"] == "3a" and r["g_khz"] == 7]
    for g in (6.8, 7.0, 7.2):
        z = evolution(sudden, g, np.array([r["t_us"] for r in points]))["sz_edge"]
        print(f"mean absolute deviation from the experiment in Fig. 3(a) for a coupling of {g} kHz: {np.abs(z - [r['value'] for r in points]).mean():.3f}")
    old = [r for r in read("adiabatic_quench_n2_fock.csv") if r["trap_shift_khz"] == 0][:101]
    compare("adiabatic_quench_n2_fock.csv on the way up", {"sz_mean": ramp((spin, (phonon + hopping + lowest) / 2, (phonon + hopping - lowest) / 2), path(5.4, 100)[0][:100], 0.01)[0]}, old)

    peak = max(r["g_khz"] for r in read("measured_ramp.csv") if r["n_ions"] == 2)
    middle, end = path(peak, 100)
    ramps = {shift: ramp((spin, phonon + shift, hopping), middle, 0.01) for shift in DRIFT}
    print(f"amplitude that the paper measures, largest difference from |<sx sx>| along the ramp, on the way up: {np.abs(ramps[0.0][2] - ramps[0.0][1])[:101].max():.1e}")
    angle = pi / 4 * (1 - np.exp(-1))
    # The couplings of the measured points of Fig. 2(f) follow this sine, see checks.py.
    way_up, readout = (peak * np.sin(angle * g / peak) / np.sin(angle) for g in (middle[:100], end[:101]))
    change = np.interp(end[:101], readout, ramp(slow, way_up, 0.01)[1]) - ramps[0.0][1][:101]
    print(f"ramp with the sine that the measured points of Fig. 2(f) follow, largest change of the correlation on the way up: {np.abs(change).max():.3f}")
    cases = {("ramp", shift, ""): values[:2] for shift, values in ramps.items()}
    cases |= {("ramp with dephasing", 0.0, coherence): dephased_ramp(slow, middle, 0.01, coherence) for coherence in COHERENCE}
    change = np.abs(cases["ramp with dephasing", 0.0, 1.0] - dephased_ramp(slow, middle, 0.01, 1.0, (80, 3))).max(1)
    print("ramp with a coherence time of 1 ms, largest change of the magnetization and the correlation with more phonons: {:.1e}, {:.1e}".format(*change))
    print(f"the same program without dephasing, largest difference from the ramp: {np.abs(cases['ramp', 0.0, ''] - dephased_ramp(slow, middle, 0.01, np.inf)).max():.1e}")
    mirrored = np.r_[middle[:100], middle[:100][::-1]]  # the text of the paper says that the sequence is reversed, unlike Fig. S7
    print("ramp with a mirrored way down: magnetization at the end {:.2f}, and with a coherence time of 1 ms {:.2f}".format(
        ramp(slow, mirrored, 0.01)[0][-1], dephased_ramp(slow, mirrored, 0.01, 1.0)[0][-1]))
    ramp_points = [r for r in read("measured_ramp.csv") if r["n_ions"] == 2]
    correlation = [(r["g_over_gc"] * critical, r["value"] / 2**0.25) for r in read("measured.csv") if r["figure"] == "2f" and r["n_ions"] == 2]
    for name, shift, factor in (("as stated", 0, 1), ("lowest mode 0.9 kHz lower", -0.9, 1), ("coupling 15% larger", 0, 1.15)):
        z, c, _ = ramp((spin, phonon + shift, hopping), factor * middle, 0.01)
        deviation = np.abs(z[:101:10] - [r["sz_mean"] for r in ramp_points[:11]]).mean(), np.mean([abs(np.interp(g, end[:101], c[:101]) - value) for g, value in correlation])
        print("ramp, {}: mean absolute deviation {:.3f} from the magnetization on the way up in Fig. S7(a) and {:.3f} from the correlation in Fig. 2(f)".format(name, *deviation))
    rows, times = [], np.arange(0, 401, 2.0)
    for (run, shift, coherence), values in cases.items():
        for k, (g, z, c) in enumerate(zip(end, *values)):
            rows.append({"run": run, "trap_shift_khz": shift, "coherence_ms": coherence, "t_us": 10.0 * k, "g_khz": float(g), "sz": float(z), "C": float(c)})
    for shift in DRIFT:
        for t, z in zip(times, evolution((sudden[0], sudden[1] + shift, sudden[2]), 7.0, times)["sz_edge"]):
            rows.append({"run": "switched on", "trap_shift_khz": shift, "coherence_ms": "", "t_us": float(t), "g_khz": 7.0, "sz": float(z), "C": ""})
    write(GENERATED / "two_ions_evolution.csv", rows)
    print("wrote two_ions.csv, two_ions_published.csv and two_ions_evolution.csv")


if __name__ == "__main__":
    main()
