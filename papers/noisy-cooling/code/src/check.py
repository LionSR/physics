"""Compare the formulas of the paper with the channels of gaussianx, which do not use the two-level systems.
usage: python code/src/check.py   (about 20 seconds)"""
import jax.numpy as jnp
import numpy as np
from scipy.optimize import minimize_scalar

import cooling as c
from compute import saturation

FAILED = []


def report(what, error, bound):
    print(f"{'ok  ' if error < bound else 'FAIL'} {what}: {error:.1e} (bound {bound:.0e})")
    if not error < bound:
        FAILED.append(what)


q, eps, _ = c.momenta(20)
steady = lambda cycle: c.occupation(q, cycle.steady_state())

rng, error = np.random.default_rng(0), 0
for _ in range(20):  # arbitrary cycles at strong coupling, with noise
    g, Delta, dt, kappa = jnp.asarray(rng.uniform(0, 1, 8)), jnp.asarray(rng.uniform(0.05, 2, 8)), rng.uniform(0.5, 2), 0.01
    n = c.stationary(*c.probabilities(eps, g, Delta, dt), np.exp(-16 * kappa * dt))
    error = max(error, abs(steady(c.driven_cycle(q, (g, Delta, dt), kappa)) - n).max())
report("rate equation with noise, Eq. (9)", error, 1e-10)

for beta in (np.inf, 2.0):
    error = max(abs(steady(c.random_cycle(q, t, eta, kappa, beta)) - c.random_occupation(eps, t, eta, kappa, beta)).max()
                for t, eta, kappa in ((4.0, 1.2, 0.02), (50.0, 0.5, 0.0), (20.0, 3.0, 1e-3)))
    report(f"random protocol, Eq. ({'11' if np.isinf(beta) else '14'})", error, 1e-10)

beta, kappa, K = 3.0, 0.01, 20.0
n = steady(c.driven_cycle(q, c.pulse(beta / np.pi, c.EMAX + 8 / beta, K, 8192), kappa))
report("single cycle with noise, Eq. (24)", abs(n - 0.5 + np.exp(-4 * kappa * K * beta / np.pi) * np.tanh(beta * eps / 2) / 2).max(), 1e-6)

z, B, tau0 = np.linspace(0, 3, 30), 2.0, 0.8
b = np.pi * tau0
p, _ = c.probabilities(z, *c.pulse(tau0, B, 22.0, 16384))
report("Demkov-Kunike formula, Eq. (21)", abs(1 - p - np.cosh(b * B) / (np.cosh(b * B) + np.cosh(b * (B - z)))).max(), 1e-5)

best = minimize_scalar(lambda e: -(e**2) * saturation(e) ** 3, bounds=(0.3, 1), method="bounded")
ratio = 0.25 * saturation(0.5) ** 3 / -best.fun
report("optimal eta 0.744", abs(best.x - 0.744), 1e-3)
report("20% of the total time and 7% of the energy", max(abs(1 - ratio - 0.20), abs(1 - ratio ** (1 / 3) - 0.07)), 6e-3)
raise SystemExit(f"failed: {FAILED}" if FAILED else 0)
