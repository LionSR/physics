from common import *
import csv
E4, P = table("echo_4x4.csv"), table("magnetization.csv")
with open(os.path.join(ROOT, "data", "infinite_u_3x3.csv")) as f: I = list(csv.DictReader(f))
inf = lambda s: np.array([(float(r["Jt"]), float(r["Ms"])) for r in I if r["source"] == s]).T
fig, ax = plt.subplots(2, 2, figsize=(3.4, 3.0), constrained_layout=True)
for a, key in zip(ax[0], ("Ms", "doublon")):
    for m, c in zip((1, 2, 3, 6), BLUES):
        p, y = column(E4, "phase_over_pi", steps=m), column(E4, key, steps=m); k = p <= 1; p, y = p[k], y[k]
        a.plot(np.r_[p, 2 - p[::-1]], np.r_[y, y[::-1]], color=c); a.plot(p, y, "o", ms=2.2, color=c, label=f"$m={m}$")
    a.axvline(1, color="k", lw=.4, ls=":"); a.set_xlabel(r"$\varphi/\pi$", labelpad=1)
ax[0, 0].axhline(0, color="k", lw=.4); ax[0, 0].set(ylabel="$M_s$", ylim=(-.65, 1.5)); ax[0, 0].legend(loc="upper center", ncol=2, columnspacing=1, handletextpad=0, borderpad=0)
ax[0, 1].set(ylabel="$\\langle N_d\\rangle/N$", ylim=(0, .24))
a = ax[1, 0]
a.plot(*inf("free"), "--", color=GRAY, lw=.9, label="$U=0$"); a.plot(*inf("infinite_U"), color=BLUE, label=r"$U=\infty$")
a.plot(*inf("phase_pi_dt0.4"), "o", ms=3, mfc="none", mec=ORANGE, mew=.7, label=r"$\varphi=\pi$, $J\delta t=0.4$")
a.plot(*inf("phase_pi_dt0.2"), "o", ms=2.4, color=ORANGE, label=r"$\varphi=\pi$, $J\delta t=0.2$")
a.axhline(0, color="k", lw=.4); a.set(xlabel="$Jt$", ylabel="$M_s$", ylim=(-.65, 1.75)); a.legend(loc="upper center", ncol=2, columnspacing=.6, handlelength=1.2, handletextpad=.3, borderpad=0, fontsize=5.5)
a = ax[1, 1]; q = dict(L=6, flux_pi=1, U_over_J=8); t = column(P, "Jt", **q)
a.plot(t, column(P, "fold_K4", **q), color=BLUES[1], label="$K=4$"); a.plot(t, column(P, "fold_K5", **q), color=BLUES[3], label="$K=5$")
y = column(P, "fold_K6", **q); k = np.isfinite(y); a.plot(t[k], y[k], "D", ms=3, color="k", label="$K=6$")
y = column(P, "published_continuous_time", **q); k = np.isfinite(y); a.plot(t[k], y[k], "--", color=GRAY, lw=.9, label="cont. time")
a.plot(t, column(P, "published_mitigated", **q), "s", ms=2, color=RED, label="published")
a.set(xlabel="$Jt$", ylabel="$M_s$", ylim=(-.05, 1.42)); a.legend(loc="upper center", ncol=2, columnspacing=.6, handlelength=1.2, handletextpad=.3, borderpad=0, fontsize=5.5)
s = a.secondary_xaxis("top", functions=(lambda x: 8 * x / 3 / np.pi, lambda p: 3 * np.pi * p / 8)); s.set_xticks([.5, 1], ["$\\varphi=\\pi/2$", "$\\pi$"]); s.tick_params(labelsize=6, pad=1)
for a, l in zip(ax.flat, "abcd"): a.text(-.02, 1.04, f"({l})", transform=a.transAxes, ha="right", va="bottom", fontsize=8)
save(fig, "fig_echo.pdf")
