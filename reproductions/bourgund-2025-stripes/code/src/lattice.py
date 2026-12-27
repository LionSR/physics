"""Couplings during the preparation of arXiv:2312.14156, from the published depths of the optical lattice (supplement, section "Experimental sequence").

usage: lattice.py          prints the couplings next to the published ones, and how long the coupling between the chains acts

The atoms start in separate chains, with depths of 3 (along the chains) and 35 (across) recoil energies. Then both depths change linearly within 56 ms to 9 and 7.
The repulsion U and the offset stay constant. At last both depths rise to 43.5 within 1.5 ms. The shape of this last ramp is not published.
Energies are frequencies in kHz (energy / h), times are in ms.
"""
from functools import cache

import numpy as np

MASS, PLANCK = 6.0151228874 * 1.66053906660e-27, 6.62607015e-34
RECOIL_X, RECOIL_Y = (PLANCK / (8 * MASS * a**2) / 1e3 for a in (1.11e-6, 1.14e-6))
U = 4.4
OFFSET = 0.65 * U
RAMP, FREEZE, DEEP = 56.0, 1.5, 43.5
START, END = (3.0, 35.0), (9.0, 7.0)


@cache
def hopping(depth, distance=1):
    """Hopping over `distance` sites in the lowest band of the lattice V sin^2(pi x / a), in units of the recoil energy."""
    n, k = np.arange(-10, 11), np.arange(-32, 32) / 32
    off = -depth / 4 * (np.eye(21, k=1) + np.eye(21, k=-1))
    energy = np.array([np.linalg.eigvalsh(np.diag((q + 2 * n) ** 2 + depth / 2) + off)[0] for q in k])
    return float(-(energy * np.cos(np.pi * distance * k)).mean())


def depths(t, slower=1.0, freeze="linear"):
    """Depths along and across the chains at the time t after the start of the ramp that couples them. slower: factor for the duration of this ramp."""
    s = t / (RAMP * slower)
    if s <= 1:
        return tuple(a + (b - a) * s for a, b in zip(START, END, strict=True))
    s = min((t - RAMP * slower) / FREEZE, 1)
    return tuple(v + (DEEP - v) * s if freeze == "linear" else v * (DEEP / v) ** s for v in END)


def couplings(t, **ramp):
    """t_x and t_y."""
    Vx, Vy = depths(t, **ramp)
    return hopping(round(Vx, 6)) * RECOIL_X, hopping(round(Vy, 6)) * RECOIL_Y


if __name__ == "__main__":
    tx, ty = couplings(RAMP)
    exchange, second = 2 * ty**2 * (1 / (U - OFFSET) + 1 / (U + OFFSET)), ty**2 / OFFSET
    print(f"t_x = {1e3 * tx:.0f} Hz (published 163(10)), t_y = {1e3 * ty:.0f} Hz (published 253(13)), U/t_x = {U / tx:.1f} (published 27(2))")
    print(f"exchange between the chains {1e3 * exchange:.0f} Hz (published 104(23)), hopping over two chains t_y^2/offset {1e3 * second:.0f} Hz = {second / tx:.2f} t_x")
    t = np.linspace(0, RAMP, 2241)
    share = np.array([(couplings(s)[1] / ty) ** 2 for s in t])
    duration = np.trapezoid(share, t)
    print("t_y^2 relative to its final value:", ", ".join(f"{d} ms before the end {np.interp(RAMP - d, t, share):.3f}" for d in (2, 4, 6, 10, 20, 30)))
    print(f"time integral of this ratio {duration:.1f} ms; phase of the exchange 2 pi J_y t = {2 * np.pi * exchange * duration:.1f}, "
          f"of the hopping over two chains {2 * np.pi * second * duration:.1f}")
