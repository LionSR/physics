"""Fig. 3: closed form of the random protocol, single-cycle Gibbs state, and random protocol with a thermal bath."""
import numpy as np
from common import BLUE, GREEN, ORANGE, dashed, panels, save, select, symbols, table
from cooling import EM, EMAX, fermi

fig, ax = panels()
L = np.log10
t = table("saturation")
ax[0].plot(t["eta"], t["closed"], color=BLUE, lw=1.1)
dashed(ax[0], t["eta"], t["inverse_F"])
symbols(ax[0], t["eta"], t["numerical"], ORANGE, "s")
ax[0].set(xlabel=r"$\eta$", ylabel="excitation ratio", xlim=(0, 1.05), ylim=(0.95, None))
t, x = table("occupations"), np.linspace(EM, EMAX, 200)
for beta, color, marker in ((1, ORANGE, "s"), (3, BLUE, "o"), (10, GREEN, "^")):
    r = select(t, beta=beta)
    dashed(ax[1], x, L(fermi(beta, x)))
    symbols(ax[1], r["eps"], L(r["n"]), color, marker)
ax[1].set(xlabel=r"$\epsilon_k$", ylabel=r"$\log_{10}n_k$")
t = table("thermal_bath")
for beta, color, marker in ((2, BLUE, "o"), (5, ORANGE, "s")):
    r = select(t, beta=beta)
    ax[2].plot(L(r["t"]), L(r["closed"]), color=color, lw=1.1)
    symbols(ax[2], L(r["t"]), L(r["numerical"]), color, marker, rf"$\beta={beta}$")
ax[2].set(xlabel=r"$\log_{10}t$", ylabel=r"$\log_{10}$ deviation")
ax[2].legend(loc="lower left", handletextpad=0.2)
save(fig, "fig_exact.pdf")
