"""Figure S7: mean magnetization while the coupling is ramped up and down again."""
import matplotlib.pyplot as plt

from common import BLUE, RUST, TEAL, save
from theories import LINES, MEASURED, band, table

PANELS = {"S7a": 2, "S7b": 6, "S7c": 10, "S7d": 16}


def main():
    fig, axes = plt.subplots(1, 4, figsize=(7.2, 3.4), layout="constrained", width_ratios=(1.5, 1, 1, 1))
    for ax, letter, (panel, n) in zip(axes, "abcd", PANELS.items()):
        band(ax, *(table("adiabatic_quench_s7.csv", "g_khz", "sz_mean", n_sites=n, trap_shift_khz=s) for s in (0, -0.3, 0.3)), color=RUST)
        ax.plot(*table("adiabatic_quench_s7.csv", "g_khz", "sz_mean", n_sites=n, trap_shift_khz=0), **LINES["variational"], label="ground state (variational)")
        if n == 2:
            for run, colour, name, chosen in (("ramp", BLUE, "exact evolution", {}), ("ramp with dephasing", TEAL, "coherence time 1 ms", {"coherence_ms": 1})):
                t, g, z = table("two_ions_evolution.csv", "t_us", "g_khz", "sz", run=run, trap_shift_khz=0, **chosen)
                ax.plot(g[t <= 1000], z[t <= 1000], color=colour, lw=1.3, label=f"{name}, up")
                ax.plot(g[t >= 1000], z[t >= 1000], color=colour, lw=0.9, ls=(0, (6, 1.5)), label=f"{name}, down")
        step, g, z, error = table("measured_ramp.csv", "step", "g_khz", "sz_mean", "error", figure=panel)
        ax.errorbar(g[step <= 10], z[step <= 10], error[step <= 10], **MEASURED, label="experiment, up")
        ax.errorbar(g[step > 10], z[step > 10], error[step > 10], **{**MEASURED, "mfc": "white", "mew": 0.7}, label="experiment, down")
        ax.set(xlim=(-0.3, 5.9), ylim=(-1.03, -0.1 if n == 2 else -0.58), xlabel=r"$g/2\pi$ (kHz)", title=f"{letter}   {n} ions")
    axes[0].set_ylabel("mean magnetization")
    entries = dict(zip(*reversed(axes[0].get_legend_handles_labels())))
    names = ["experiment, up", "experiment, down", "exact evolution, up", "exact evolution, down", "coherence time 1 ms, up", "coherence time 1 ms, down", "ground state (variational)"]
    fig.legend([entries[k] for k in names], names, loc="outside upper left", ncols=4)
    save(fig, "figS7")


if __name__ == "__main__":
    main()
