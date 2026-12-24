"""Compute the tables in data/. usage: python code/src/compute.py [table ...] [--out DIR]   (default: all, into data/)"""
import argparse
import itertools
from pathlib import Path

import jax.numpy as jnp
import numpy as np
from gaussianx.experiment import process_map, write_rows
from gaussianx.models import gaussian_cooling as gc
from scipy.integrate import quad
from scipy.special import j0

import cooling as c

SIZES, KAPPAS = (10, 20, 40, 80, 160, 320), (1e-7, 1e-6, 1e-5, 1e-4, 1e-3)


def saturation(eta):
    """F(eta) of Eq. (12)."""
    return 2 * quad(lambda y: (1 - y) * j0(4 * eta * y), 0, 1)[0]


LEADING = {"random": c.random_leading, "sweep": c.sweep_leading}


def channel(protocol, q, x, kappa=0.0):
    """Channel of one cycle of length x (mean time x for the random protocol)."""
    return c.random_cycle(q, x, kappa=kappa) if protocol == "random" else c.driven_cycle(q, c.sweep(x), kappa)


def modes(g):
    q, eps, _ = c.momenta(400)
    cycle = channel("sweep", q, c.C * c.W / (2 * np.pi * g**2))
    n = c.occupation(q, cycle.steady_state())
    decay = 1 - memory(q, cycle)
    return [dict(g=g, eps=e, decay=d, e_over_g2=2 * x / g**2) for e, d, x in zip(eps, decay, n)]


def cycle_length(protocol, x):
    if protocol == "single":
        return [single_optimum(100, [x], 0.0)]
    q, eps, w = c.momenta(100)
    n = c.occupation(q, channel(protocol, q, x).steady_state())
    return [dict(protocol=protocol, kappa=0.0, length=x, e=c.relative(n, eps, w), formula=c.relative(LEADING[protocol](eps, x), eps, w))]


def single_optimum(N, lengths, kappa):
    """Lowest relative energy of the single cycle over a grid of T, K and B. The search uses the two-level systems."""
    q, eps, w = c.momenta(N)
    best, lowest = None, np.inf
    for T, K, b in itertools.product(lengths, np.geomspace(2, 14, 22), (0.6, 0.8, 1.0, 1.2, 1.5)):
        lam = np.exp(-2 * kappa * T)
        if 1 - lam > lowest:
            continue
        shape = (T / 2 / K, b * c.EMAX, K)
        e = c.relative(c.stationary(*c.probabilities(eps, *c.pulse(*shape, 500)), lam), eps, w)
        if e < lowest:
            best, lowest = (T, shape), e
    n = c.occupation(q, c.driven_cycle(q, c.pulse(*best[1]), kappa).steady_state())
    return dict(protocol="single", kappa=kappa, length=best[0], e=c.relative(n, eps, w), formula="")


def noise(protocol, kappa):
    if protocol == "single":
        return [single_optimum(100, np.geomspace(8, 200, 40), kappa)]
    q, eps, w = c.momenta(100)
    grid = np.geomspace(1, 1e6, 20001)
    e = [c.relative(LEADING[protocol](eps, x, kappa), eps, w) for x in grid]
    x = grid[np.argmin(e)] * 1.15 ** np.arange(-5, 6)
    y = [c.relative(c.occupation(q, channel(protocol, q, v, kappa).steady_state()), eps, w) for v in x]
    i = int(np.argmin(y))
    assert 0 < i < len(x) - 1
    return [dict(protocol=protocol, kappa=kappa, length=x[i], e=y[i], formula=min(e))]


def excited(q):
    return gc.highest_state(c.THETA, q)


def memory(q, cycle):
    """p - q of each mode, the factor by which one cycle multiplies the distance from the stationary occupation."""
    return c.occupation(q, cycle(excited(q))) - c.occupation(q, cycle(jnp.eye(2) - excited(q)))


def total_time(protocol, N):
    """Total time until at most DELTA_F excitations are left, from the state of highest energy."""
    q, eps, w = c.momenta(N)
    if protocol == "single":
        return [single_time(N)]
    x = (w * LEADING[protocol](eps, 1.0)).sum() / (c.DELTA_F / 2)
    cycle = channel(protocol, q, x)
    n = c.occupation(q, cycle.steady_state())
    r = memory(q, cycle)
    left = lambda m: (w * (n + (1 - n) * r**m)).sum()
    lo, hi = 0, 1
    while left(hi) > c.DELTA_F:
        lo, hi = hi, 2 * hi
    while hi - lo > 1:
        mid = (lo + hi) // 2
        lo, hi = (lo, mid) if left(mid) <= c.DELTA_F else (mid, hi)
    removed = 2 * np.pi * c.ETA**2 / (x * c.W) if protocol == "random" else c.C
    return [dict(protocol=protocol, N=N, length=x, cycles=hi, total=hi * x, formula=np.log(2 * N / c.DELTA_F) / removed * x)]


def single_time(N):
    """Shortest single cycle on a grid that leaves at most DELTA_F excitations."""
    q, eps, w = c.momenta(N)
    grid = itertools.product(np.geomspace(0.6, 2.2, 15) * np.log(2 * N / c.DELTA_F) / c.EM / np.pi, (0.6, 0.8, 1.0, 1.2, 1.5), np.arange(2, 13, 0.5))
    for tau0, b, K in sorted(grid, key=lambda s: s[0] * s[2]):
        if (w * c.probabilities(eps, *c.pulse(tau0, b * c.EMAX, K, 600))[0]).sum() <= c.DELTA_F:
            break
    n = c.occupation(q, c.driven_cycle(q, c.pulse(tau0, b * c.EMAX, K))(excited(q)))
    assert (w * n).sum() <= 1.001 * c.DELTA_F
    return dict(protocol="single", N=N, length=2 * K * tau0, cycles=1, total=2 * K * tau0, formula="")


def saturation_table(eta):
    q, eps, w = c.momenta(80)
    lead = (w * c.random_leading(eps, 300.0)).sum()
    return [dict(eta=eta, numerical=(w * c.occupation(q, c.random_cycle(q, 300.0, eta).steady_state())).sum() / lead,
                 closed=(w * c.random_occupation(eps, 300.0, eta)).sum() / lead, inverse_F=1 / saturation(eta))]


def occupations(beta):
    """One cycle from the maximally mixed state, K = 24, B = eps_M + 8/beta."""
    q, eps, _ = c.momenta(40)
    cycle = c.driven_cycle(q, c.pulse(beta / np.pi, c.EMAX + 8 / beta, 24.0, 20000))
    n = c.occupation(q, cycle(jnp.broadcast_to(jnp.eye(2) / 2, (len(q), 2, 2))))
    return [dict(beta=beta, eps=e, n=x) for e, x in zip(eps, n)]


def mean_error(n, beta, eps, w):
    """Mean distance of the occupations from the Fermi distribution."""
    return (w * abs(n - c.fermi(beta, eps))).sum() / w.sum()


def thermal_bath(beta, t):
    """Random protocol with the bath occupied with probability f(Delta), and with an empty bath."""
    q, eps, w = c.momenta(100)
    n = lambda b: c.occupation(q, c.random_cycle(q, t, beta=b).steady_state())
    return [dict(beta=beta, t=t, numerical=mean_error(n(beta), beta, eps, w),
                 closed=mean_error(c.random_occupation(eps, t, beta=beta), beta, eps, w), vacuum=mean_error(n(np.inf), beta, eps, w))]


def thermal_noise(beta, kappa):
    q, eps, w = c.momenta(100)
    T = np.geomspace(3, 600, 60)
    e = [mean_error(c.occupation(q, c.random_cycle(q, t, kappa=kappa, beta=beta).steady_state()), beta, eps, w) for t in T]
    return [dict(beta=beta, kappa=kappa, t=T[np.argmin(e)], error=min(e))]


def thermal_spread(beta, t):
    """Variance of n_k along one random sequence, from Eq. (7), in units of f(1 - f), averaged over the modes."""
    _, eps, w = c.momenta(100)
    f, g, rng = c.fermi(beta, eps), c.ETA / t, np.random.default_rng(1)
    n, total, square, count = f.copy(), 0, 0, 0
    for j in range(int(400 * t)):
        D, tau = rng.uniform(c.D0, c.D1), rng.uniform(0, 2 * t)
        a, b = (4 * g * g / x * np.sin(np.sqrt(x) * tau / 2) ** 2 for x in ((eps - D) ** 2 + 4 * g * g, (eps + D) ** 2 + 4 * g * g))
        n = (1 - a - b) * n + b + c.fermi(beta, D) * (a - b)
        if j > 80 * t:
            total, square, count = total + n, square + n * n, count + 1
    return [dict(beta=beta, t=t, variance=((square / count - (total / count) ** 2) / (f * (1 - f))).mean())]


def gibbs_time(beta, N):
    """Shortest single cycle for which the errors of the N occupations add up to at most 0.1, from the two-level systems."""
    _, eps, w = c.momenta(N)
    f, best = c.fermi(beta, eps), None
    for b, K in itertools.product((0.25, 0.5, 1, 1.5, 2, 3, 4, 5, 6, 8, 10), np.arange(3, 26, 0.5)):
        T, B = 2 * K * beta / np.pi, c.EMAX + b / beta
        if best and T >= best["T"]:
            break
        p, q = c.probabilities(eps, *c.pulse(beta / np.pi, B, K, 1500))
        if (w * np.maximum(abs(p - f), abs(q - f))).sum() <= 0.1:
            best = dict(beta=beta, N=N, T=T, B=B, K=K)
    return [best]


PAIRS = lambda *a: list(itertools.product(*a))
TABLES = {
    "modes": (modes, [(g,) for g in (0.05, 0.02, 0.01)]),
    "cycle_length": (cycle_length, PAIRS(("random", "sweep"), np.geomspace(20, 1500, 16)) + PAIRS(("single",), (10, 15, 20, 30, 40, 50, 60, 80))),
    "total_time": (total_time, PAIRS(("random", "sweep"), SIZES) + PAIRS(("single",), SIZES + (10**6,))),
    "noise": (noise, PAIRS(("random", "sweep", "single"), KAPPAS)),
    "saturation": (saturation_table, [(x,) for x in np.linspace(0.05, 1, 20)]),
    "occupations": (occupations, [(1.0,), (3.0,), (10.0,)]),
    "thermal_bath": (thermal_bath, PAIRS((2.0, 5.0), (25.0, 50.0, 100.0, 200.0, 400.0, 800.0))),
    "thermal_noise": (thermal_noise, PAIRS((2.0, 5.0), (1e-7, 1e-6, 1e-5, 1e-4))),
    "thermal_spread": (thermal_spread, PAIRS((2.0, 5.0), (50.0, 200.0))),
    "gibbs_time": (gibbs_time, PAIRS((2.0,), (10, 100, 1000, 10**4, 10**5)) + PAIRS((1.0, 5.0, 20.0), (100,))),
}

def point(name, arguments):
    """Rows of one grid point of the table `name`."""
    return TABLES[name][0](*arguments)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tables", nargs="*", help=", ".join(TABLES))
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parents[2] / "data")
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    jobs = [(name, a) for name in args.tables or TABLES for a in TABLES[name][1]]
    results = zip(jobs, process_map(point, *zip(*jobs), workers=args.workers))
    for name, group in itertools.groupby(results, key=lambda r: r[0][0]):
        rows = [{k: f"{v:.10g}" if isinstance(v, float) else v for k, v in row.items()} for _, part in group for row in part]
        write_rows(args.out / f"{name}.csv", rows)
        print(name, len(rows), flush=True)
