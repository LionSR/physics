"""Collect the raw outputs of the superposition runs into half_filling.csv, dopants_twelve_sites.csv and no_doublons.csv.

usage: collect.py <raw folder> <signed sum, 16 sites (csv)> <signed sum, 36 and 64 sites (csv)> <output folder>

The raw folder holds the outputs of half_filling.py (half/<sites>-<job>.npz), twelve_sites.py (twelve/<electrons>_<t'>_<U>-<part>.npz) and
exact_twelve_sites.py (exact/<electrons>_<t'>_<U>-<worker>.npz). Both signed-sum tables have the columns of points.csv in the reproduction
record that data/README.md names.
"""
import csv
import glob
import sys

import numpy as np

from tables import write

STATES = {"imaginary times": 0, "single exchanges": 1, "exchanges and hops": 2}
NAMES = ["C10", "C11", "C20", "hole", "hole nn", "hole edge", "hole opposite", "doublon", "doublon nn", "doublon edge", "doublon opposite"]


def reweighted(pattern, state, b, blocks=20):
    """Averages over initial states drawn from the guide, reweighted to the superposition, with jackknife errors."""
    files = [np.load(f) for f in sorted(glob.glob(pattern))]
    log_w, features, obs = (np.concatenate([f[k] for f in files]) for k in ("log_w", "features", "obs"))
    r = log_w[:, state, b] - features @ files[0]["theta"]
    r, o = np.exp(r - r.max()), obs[:, state, b, :3]
    block = np.arange(len(r)) % blocks
    jack = np.array([(r[block != k] @ o[block != k]) / r[block != k].sum() for k in range(blocks)])
    return r @ o / r.sum(), np.sqrt((blocks - 1) * jack.var(axis=0)), len(r), r.sum() ** 2 / (r @ r)


def exact(pattern):
    """Thermal averages from random vectors in every block of momentum and particle numbers, with bootstrap errors."""
    f = [np.load(x) for x in sorted(glob.glob(pattern))]
    assert list(f[0]["names"]) == [*NAMES, "free", *(f"free {name}" for name in NAMES)]
    d, k, shift, z, a = (np.concatenate([x[key] for x in f]) for key in ("d", "k", "shift", "z", "num"))
    g = np.exp(shift - shift.max(axis=0))
    z, a = z * g, a * g[..., None]
    blocks = [np.flatnonzero((d == p) & (k == q)) for p, q in sorted(set(zip(d.tolist(), k.tolist())))]
    rng = np.random.default_rng(1)

    def total(draw):
        chosen = [rng.choice(i, len(i)) if draw else i for i in blocks]
        return sum(a[i].mean(axis=0) for i in chosen) / sum(z[i].mean(axis=0) for i in chosen)[:, None]

    return f[0]["betas"], total(False), np.std([total(True) for _ in range(200)], axis=0)


def superposition(pattern):
    """Sum over all initial states of twelve sites: averages [state, beta, observable] in the order of NAMES."""
    f = [np.load(x) for x in sorted(glob.glob(pattern))]
    log_z = np.stack([x["log_z"] for x in f])
    w = np.exp(log_z - log_z.max(axis=0))
    spin, extra = (np.einsum("fgb,fgb...->gb...", w, np.stack([x[k] for x in f])) / w.sum(axis=0)[..., None] for k in ("spin", "extra"))
    extra = extra.reshape(*extra.shape[:2], 2, 7)
    return np.concatenate([spin, extra[..., 0, 2:6], extra[..., 1, 2:6]], axis=-1)


def connected(a, dopants=((3, "hole"), (7, "doublon"))):
    """C2(1), C2(sqrt2), C2(2) and, for holes and doublons, the square bond, the diamond bond and the pair across the dopant."""
    out = {"C2(1)": a[..., 0], "C2(sqrt2)": a[..., 1], "C2(2)": a[..., 2]}
    for i, dopant in dopants:
        n = a[..., i]
        out |= {f"{dopant}: square bond": a[..., i + 1] / n - a[..., 0], f"{dopant}: diamond bond": a[..., i + 2] / n - a[..., 1],
                f"{dopant}: across": a[..., i + 3] / n}
    return out


def signed_sum(table, size, beta, second, dt):
    rows = [r for r in table if (float(r["size"]), float(r["beta"]), float(r["mu"]), float(r["second"]), float(r["dt"])) == (size, beta, 0, second, dt)]
    if len(rows) != 1:
        return None
    return np.array([[float(rows[0][f"C2 {d}{e}"]) for d in ("1,0", "1,1", "2,0")] for e in ("", " error")])


def main():
    raw, small, large, out = sys.argv[1:]
    tables = {16: list(csv.DictReader(open(small)))}
    tables[36] = tables[64] = list(csv.DictReader(open(large)))
    betas, ed, ed_error = exact(f"{raw}/exact/12_0.14_11.2-*.npz")
    full = superposition(f"{raw}/twelve/12_0.14_11.2-*.npz")
    rows = []
    for beta in (2.0, 2.5, 3.0, 3.5, 4.0):
        i = list(betas).index(beta)
        correction, correction_error = None, None
        for sites in (12, 16, 36, 64):
            if sites == 12:
                value, error, source = ed[i, :3], ed_error[i, :3], "exact"
            else:
                size = int(sites**0.5)
                fine, coarse = (signed_sum(tables[sites], size, beta, 0, dt) for dt in (0.05, 0.1))
                if coarse is not None:  # both time steps: extrapolate to zero in the square of the step
                    value = (4 * fine[0] - coarse[0]) / 3
                    error = np.hypot(4 * fine[1], coarse[1]) / 3
                    correction, correction_error = value - fine[0], np.hypot(fine[1], coarse[1]) / 3
                    source = "signed sum, time step extrapolated"
                else:  # 64 sites: one time step, corrected by the extrapolation on 36 sites
                    second = 0 if fine is not None else -0.027
                    fine = fine if fine is not None else signed_sum(tables[sites], size, beta, second, 0.05)
                    value, error = fine[0] + correction, np.hypot(fine[1], correction_error)
                    source = f"signed sum, time step corrected on 36 sites, second-neighbour hopping {second}"
            for name, state in list(STATES.items())[:2]:
                if sites == 12:
                    v, e, count, effective = full[state, i, :3], np.zeros(3), "all", "all"
                else:
                    b = [0.0, 2.0, 2.5, 3.0, 3.5, 4.0].index(beta)
                    v, e, count, effective = reweighted(f"{raw}/half/{sites}-*.npz", state, b)
                for k, observable in enumerate(("C2(1)", "C2(sqrt2)", "C2(2)")):
                    rows.append(dict(sites=sites, T=round(1 / beta, 4), state=name, observable=observable, value=round(v[k], 5), error=round(e[k], 5),
                                     reference=round(value[k], 5), reference_error=round(error[k], 5), reference_source=source,
                                     initial_states=count, effective_samples=effective if isinstance(effective, str) else round(effective)))
    write(f"{out}/half_filling.csv", rows)
    rows = []
    for i, beta in enumerate(betas):
        for k, observable in enumerate(("C2(1)", "C2(sqrt2)", "C2(2)")):
            every, free = ed[i, k], ed[i, len(NAMES) + 1 + k] / ed[i, len(NAMES)]
            rows.append(dict(T=round(1 / beta, 4), observable=observable, all_states=round(every, 5), without_doublons=round(free, 5), ratio=round(free / every, 4)))
    write(f"{out}/no_doublons.csv", rows)
    rows = []
    for electrons, tprime, u in ((12, "0.14", "11.2"), (11, "0.14", "11.2"), (10, "0.14", "11.2"), (11, "-0.14", "11.2"), (10, "-0.14", "11.2"), (11, "0.0", "6.5")):
        betas, a, _ = exact(f"{raw}/exact/{electrons}_{tprime}_{u}-*.npz")
        reference, trial = connected(a), connected(superposition(f"{raw}/twelve/{electrons}_{tprime}_{u}-*.npz"))
        free = connected(a[..., len(NAMES) + 1:] / a[..., [len(NAMES)]], ((3, "hole"),)) if electrons == 11 else {}
        for i, beta in enumerate(betas):
            if beta not in (2.0, 3.0, 4.0):
                continue
            for observable in reference:
                rows.append(dict(electrons=electrons, tprime=tprime, U=u, T=round(1 / beta, 4), observable=observable, exact=round(reference[observable][i], 5),
                                 exact_without_doublons=round(free[observable][i], 5) if observable in free else "",
                                 **{name: round(trial[observable][s, i], 5) for name, s in STATES.items()}))
    write(f"{out}/dopants_twelve_sites.csv", rows)


if __name__ == "__main__":
    main()
