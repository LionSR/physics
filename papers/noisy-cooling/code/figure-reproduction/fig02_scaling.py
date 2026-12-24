"""Fig. 2: energy against the length of the cycle, total time against N, and optimal energy against the noise rate."""
import numpy as np
from common import PROTOCOLS, dashed, panels, save, select, symbols, table

fig, ax = panels()
L = np.log10
for a, name, x, y in zip(ax, ("cycle_length", "total_time", "noise"), ("length", "N", "kappa"), ("e", "total", "e")):
    t = table(name)
    for protocol, style in PROTOCOLS.items():
        r = select(t, protocol=protocol)
        r = {k: v[r[x] <= 1500] for k, v in r.items()}
        symbols(a, L(r[x]), L(r[y]), *style)
        if protocol != "single":
            dashed(a, L(r[x]), L(r["formula"]))
ax[0].set(xlabel=r"$\log_{10}T_{\rm c}$", ylabel=r"$\log_{10}e$", ylim=(-7, 0))
ax[0].legend(loc="lower left", handletextpad=0.2, borderpad=0.1)
ax[1].set(xlabel=r"$\log_{10}N$", ylabel=r"$\log_{10}T_F$")
ax[2].set(xlabel=r"$\log_{10}\kappa$", ylabel=r"$\log_{10}e_{\rm opt}$")
save(fig, "fig_scaling.pdf")
