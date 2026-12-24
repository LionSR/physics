"""Fig. 1: the cycles, and the decay and heating of the individual modes in the sweep."""
import numpy as np
from common import BLUE, GREEN, ORANGE, dashed, panels, save, select, table
from cooling import D0, D1, EM, EMAX, P, W

fig, ax = panels()
s, a = np.linspace(0, 1, 400), ax[0]
a.axhspan(EM, EMAX, color=ORANGE, alpha=0.25, lw=0)
a.text(0.04, 0.8, r"$\epsilon_k$", color=ORANGE)
a.plot(s, D1 - W * s, color=BLUE, lw=1.2)
a.text(0.62, 0.86, r"$\Delta(\tau)$")
a.plot([0, 0, 1, 1], [-0.75, -0.35, -0.35, -0.75], color=BLUE, lw=1.2)
x = 7 * s - 3.5
a.plot(s, 0.82 * (1 - np.tanh(x)), color=GREEN, lw=1.2)
a.plot(s, -0.75 + 0.5 / np.cosh(x), color=GREEN, lw=1.2)
a.text(0.4, -0.63, r"$g(\tau)$")
a.set(xlabel=r"$\tau/T_{\rm c}$", ylabel="energy", ylim=(-0.9, 1.75), xlim=(-0.05, 1.05), yticks=[0, D0, EM, EMAX, D1],
      yticklabels=["0", r"$\Delta_m$", r"$\epsilon_m$", r"$\epsilon_M$", r"$\Delta_M$"])
a.minorticks_off()
t = table("modes")
for g, color in ((0.05, ORANGE), (0.02, BLUE), (0.01, GREEN)):
    r = select(t, g=g)
    ax[1].plot(r["eps"], r["decay"], color=color, lw=1, label=f"$g={g}$")
    ax[2].plot(r["eps"], r["e_over_g2"], color=color, lw=0.7)
x = np.linspace(EM, EMAX, 200)
dashed(ax[1], x, 0 * x + P)
dashed(ax[2], x, 2 * (1 / (x + D0) ** 2 + 1 / (x + D1) ** 2) / P)
ax[2].plot(x, 2 * (1 / (x + D0) + 1 / (x + D1)) ** 2 / P, ":", color="k", lw=1.1)
ax[1].set(xlabel=r"$\epsilon_k$", ylabel=r"$1-p+q$", ylim=(0, 1))
ax[1].legend(loc="lower right")
ax[2].set(xlabel=r"$\epsilon_k$", ylabel=r"$e_k/g^2$", ylim=(0, None))
save(fig, "fig_modes.pdf")
