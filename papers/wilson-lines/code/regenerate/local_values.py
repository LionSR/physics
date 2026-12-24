"""One- and two-point values: published exact, mitigated and tensor-network values, and averages of the raw shots.

Writes data/local_values_5x5.csv and _6x6.csv (state of singlets with two holes) and
data/local_values_neel_4x4.csv, _5x5.csv and _6x6.csv (Neel state with two holes).
Needs the downloaded files, see download.py. The rows `circuit` of the 4 x 4 table are
averages over samples of the exact state vector.
"""

import numpy as np

from common import Clock, compare, finish, flat, options, parallel
from hdlines import state_vector, zenodo
from hdlines.lattice import ALL_TIMES, EARLY, LATE, constrained_pairs, features, value_names

WINDOWS = (0.3, 0.35, 0.4, 0.45, 0.5), (0.6, 0.65, 0.7, 0.75, 0.8), (1.0, 1.05, 1.1, 1.15, 1.2)
NEEL_TIMES = sum(WINDOWS, ())


def rows(L, flux, U, source, values, bond_dimension=None):
    """`values` maps times to one number per name."""
    names, key = value_names(L), dict(size=L, flux=flux, U=U)
    return [
        key | dict(time=t, source=source, bond_dimension=bond_dimension) | dict(zip(names, v, strict=True))
        for t, v in values.items()
    ]


def published(state, L, flux, U, method, times, bond_dimension=None):
    found = zenodo.local_values(state, L, flux, U, method, bond_dimension)
    a, b = constrained_pairs(L, opposite_spins=True).T
    return {t: np.concatenate([found[t][0], found[t][1][a, b]]) for t in times}


def average(samples, L):
    return features(samples, constrained_pairs(L, opposite_spins=True)).mean(0)


def singlets(job):
    L, flux, U, quick = job
    times = ALL_TIMES[::6] if quick else ALL_TIMES
    method = "exact" if U == 0 else "mitigated"
    out = rows(L, flux, U, method, published(zenodo.SINGLETS, L, flux, U, method, times))
    if U == 0:  # for the test of the mitigated constraints
        late = tuple(t for t in times if t in LATE)
        out += rows(L, flux, U, "mitigated", published(zenodo.SINGLETS, L, flux, U, "mitigated", late))
    chi = {(6, "0", 4): 1024, (6, "0", 8): 1024, (6, "pi", 4): 1024, (6, "pi", 8): None}.get((L, flux, U), 2048)
    if chi:
        out += rows(L, flux, U, "tensor_network", published(zenodo.SINGLETS, L, flux, U, "TDVP", times, chi), chi)
    if L == 6 and U < 8:
        raw = {t: average(zenodo.shots(zenodo.SINGLETS, L, flux, U, t)[0], L) for t in times if t in LATE}
        out += rows(L, flux, U, "raw", raw)
    return out


def neel(job):
    L, U, quick = job
    times = NEEL_TIMES[:3] if quick else NEEL_TIMES
    out = []
    if L == 4:
        method = "exact" if U == 0 else "mitigated"
        out += rows(L, "0", U, method, published(zenodo.NEEL, L, "0", U, method, times))
        if not quick:
            samples = {t: state_vector.neel_circuit(L, U, (t,))[t] for t in times}
            out += rows(L, "0", U, "circuit", {t: average(s, L) for t, s in samples.items()})
    if U == 0:
        raw = {t: average(zenodo.shots(zenodo.NEEL, L, "0", 0, t)[0], L) for t in times if t in EARLY}
        out += rows(L, "0", 0, "raw", raw)
    return out


def main():
    args, clock, fine = options(__doc__), Clock(), True
    jobs = [(L, flux, U, not args.all) for L in (5, 6) for flux in ("0", "pi") for U in (0, 4, 8)]
    done = dict(zip(jobs, parallel(singlets, jobs, args.workers), strict=True))
    jobs = [
        (4, 0, not args.all),
        (4, 4, not args.all),
        (4, 8, not args.all),
        (5, 0, not args.all),
        (6, 0, not args.all),
    ]
    done_neel = dict(zip(jobs, parallel(neel, jobs, min(args.workers, 2)), strict=True))
    for text, results, sizes in (("", done, (5, 6)), ("neel_", done_neel, (4, 5, 6))):
        for L in sizes:
            table = flat(v for job, v in results.items() if job[0] == L)
            tolerance = dict.fromkeys(value_names(L)[:3] + value_names(L)[-3:], 2e-3)
            fine &= compare(f"local_values_{text}{L}x{L}.csv", table, ("flux", "U", "time", "source"), tolerance)
    finish(fine, clock)


if __name__ == "__main__":
    main()
