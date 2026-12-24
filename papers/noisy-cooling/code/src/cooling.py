"""The three protocols of the paper. Equation numbers refer to paper/main.pdf.

The numerical results come from gaussianx: the channel of one cycle on the correlation matrix of (a_k, a_-k^dag),
from the 4x4 Hamiltonian of system and bath. It does not use the factorization into two-level systems.
The formulas of the paper are the functions below the line.
"""
import jax
import jax.numpy as jnp
import numpy as np
from gaussianx.models import gaussian_cooling as gc

jax.config.update("jax_enable_x64", True)
THETA = np.pi / 3
ETA, C, DELTA_F = 0.5, 1.2564312, 0.1          # g t of the random protocol, 2 pi g^2/v of the sweep, bound on the infidelity
EM, EMAX = np.sqrt(1 - np.sin(2 * THETA)), np.sqrt(1 + np.sin(2 * THETA))
D0, D1 = EM / 2, EMAX + EM / 2                 # range of the bath frequencies
W, P = D1 - D0, 1 - np.exp(-C)


def momenta(N):
    """Momenta 0..pi, their energies and multiplicities. Above N = 400, the momenta of N = 320 stand for all of them."""
    m = N if N <= 400 else 320
    k = np.arange(m // 2 + 1)
    q = jnp.asarray(2 * np.pi * k / m)
    return q, np.asarray(gc.dispersion(THETA, q)), np.where((k == 0) | (k == m // 2), 1.0, 2.0) * N / m


def occupation(q, Gamma):
    """n_k of the correlation matrices Gamma."""
    return np.asarray((gc.energy(THETA, q, Gamma) / gc.dispersion(THETA, q) + 1) / 2)


def relative(n, eps, w):
    """Relative energy for the occupations n."""
    return float(2 * (w * eps * n).sum() / (w * eps).sum())


def fermi(beta, x):
    return 1 / (np.exp(beta * x) + 1)


def frequencies(t):
    """Bath frequencies, at least 1024 and dense enough for the resonances of width 1/t."""
    return np.linspace(D0, D1, 1 << int(np.ceil(np.log2(max(1024, 2 * W * t)))))


def random_cycle(q, t, eta=ETA, kappa=0.0, beta=np.inf):
    """Mean channel of one cycle of the random protocol. For finite beta, the bath is occupied with probability f(Delta)."""
    Delta = jnp.asarray(frequencies(t))
    return gc.mean_cycle(THETA, eta / t, Delta, t, q, kappa, fermi(beta, Delta))


def sweep(T, fine=8):
    """g, Delta and time step of the sweep. The number of steps is a power of two, to reuse the compiled program."""
    n = 1 << int(np.ceil(np.log2(max(fine * T, 512))))
    return jnp.full(n, np.sqrt(C * W / (2 * np.pi * T))), jnp.asarray(D1 - W * (np.arange(n) + 0.5) / n), T / n


def driven_cycle(q, controls, kappa=0.0):
    """Channel of one cycle with the controls (g, Delta, dt) of `sweep` or `pulse`."""
    return gc.driven_cycle(THETA, *controls, q, kappa)


def pulse(tau0, B, K, steps=2048):
    """g, Delta and time step of the single cycle, Eq. (4)."""
    x = ((np.arange(steps) + 0.5) / steps * 2 - 1) * K
    g = np.sqrt(B**2 + 0.25 / tau0**2) / 2 / np.cosh(x)
    return jnp.asarray(g), jnp.asarray(B * (1 - np.tanh(x))), 2 * K * tau0 / steps


# ---------------------------------------------------------------------------------------------------- formulas of the paper


def survival(z, g, dt):
    """Probability that H(z) of Eq. (6) leaves its initial state unchanged; z has shape (steps, modes)."""
    a, b = np.ones(z.shape[1], complex), np.zeros(z.shape[1], complex)
    for zz, gg in zip(z, g):
        om = np.sqrt(zz**2 / 4 + gg**2)
        co, s = np.cos(om * dt), np.sinc(om * dt / np.pi) * dt
        a, b = (co - 0.5j * s * zz) * a - 1j * s * gg * b, -1j * s * gg * a + (co + 0.5j * s * zz) * b
    return abs(a) ** 2


def probabilities(eps, g, Delta, dt):
    """(p, q) of one cycle."""
    Delta, g = np.asarray(Delta)[:, None], np.asarray(g)
    return survival(eps - Delta, g, dt), 1 - survival(eps + Delta, g, dt)


def stationary(p, q, lam=1.0):
    """Stationary occupation of Eq. (9)."""
    return (lam * q + (1 - lam) / 2) / (1 - lam * (p - q))


def random_occupation(eps, t, eta=ETA, kappa=0.0, beta=np.inf):
    """Eq. (14), which is Eq. (11) for beta = infinity."""
    Delta, g = frequencies(t), eta / t

    def S(om):
        x = 2 * t * (2 * kappa + 1j * om)
        return (-np.expm1(-x) / x).real

    s0 = S(0.0) if kappa else 1.0
    alpha = lambda om2: 2 * g**2 / om2 * (s0 - S(np.sqrt(om2)))
    A = np.zeros((3, len(eps)))
    for D in np.array_split(Delta[:, None], max(1, len(Delta) // 4096)):
        cool, heat = alpha((eps - D) ** 2 + 4 * g**2), alpha((eps + D) ** 2 + 4 * g**2)
        A += [cool.sum(0), heat.sum(0), (fermi(beta, D) * (cool - heat)).sum(0)]
    cool, heat, thermal = A / len(Delta)
    return ((1 - s0) / 2 + heat + thermal) / (1 - s0 + cool + heat)


def random_leading(eps, t, kappa=0.0):
    """Eq. (13) with F = 1, as an occupation."""
    return W / (np.pi * t * (eps + D0) * (eps + D1)) + kappa * W * t**2 / (2 * np.pi * ETA**2)


def sweep_leading(eps, T, kappa=0.0):
    """Eq. (19) as an occupation, with g^2 from Eq. (3)."""
    return (C * W / (2 * np.pi * T) * (1 / (eps + D0) ** 2 + 1 / (eps + D1) ** 2) + kappa * T) / P
