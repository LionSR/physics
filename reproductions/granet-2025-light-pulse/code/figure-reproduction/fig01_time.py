"""Fig. 1: four averages of the pair correlation against time, on the device and in the three calculated circuits."""
from common import BLUE, GOLD, GRAY, INK, RUST, plt, save
from compare import PULSE, TIMES, predict, tables
from table02_errors import QUANTITIES

SERIES = {  # name of the circuit in the tables: label, line and marker
    "light-2": ("Exact circuit", dict(color=BLUE, marker="s", lw=1.5)),
    "dark-2": ("Circuit without light", dict(color=RUST, marker="^", lw=1.2, ls=(0, (5, 2)))),
    "light-12": ("Pulse in 12 steps", dict(color=GOLD, marker="D", lw=1.2, ls=(0, (4, 1.3, 1, 1.3)))),
}
RAW = dict(fmt="o", ms=4.5, color=INK, elinewidth=0.9, zorder=5)
MITIGATED = dict(fmt="o", ms=4.5, mfc="white", color=GRAY, elinewidth=0.9, zorder=4)
SHIFT = 0.03  # of the mitigated values in time, as in the paper


def main():
    measured, circuits = tables()
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 4.7), sharex=True, layout="constrained")
    for letter, ax, (name, title) in zip("abcd", axes.flat, QUANTITIES.items()):
        ax.axvspan(0, PULSE, color="0.94", lw=0, zorder=0)
        ax.axhline(0, color="0.8", lw=0.5, zorder=0)
        for circuit, (_, style) in SERIES.items():
            times = sorted(t for c, t, o in circuits if c == circuit and o == name)
            every = 6 if circuit == "light-12" else 1  # one marker for each long step
            ax.plot(times, [predict(circuits, circuit, t, name)[0] for t in times], markevery=every, ms=3.2, mew=0, **style)
        for suffix, shift, style in (("", 0, RAW), ("_mitigated", SHIFT, MITIGATED)):
            points = [(t + shift, *measured[stage, name + suffix]) for stage, t in TIMES.items() if (stage, name + suffix) in measured]
            if points:
                x, y, error = zip(*points)
                ax.errorbar(x, y, yerr=error, **style)
        ax.set_title(f"{letter}  {title}")
        ax.set_xlim(-0.05, 1.6)
        ax.set_xticks([0, 0.375, 0.75, 1.125, 1.5], ["0", "0.375", "0.75", "1.125", "1.5"])
    axes[0, 0].text(PULSE / 2, 0.66, "light pulse", ha="center", color=GRAY)
    axes[0, 1].axhline(0.25, color=GRAY, lw=0.7, ls=(0, (1, 2)), zorder=1)
    axes[0, 1].text(0.02, 0.256, "random state", color=GRAY)
    for ax in axes[1]:
        ax.set_xlabel(r"Time $s$ ($1/t$)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Per site")
    first = axes[0, 0]
    handles = [first.errorbar([], [], yerr=[], **style) for style in (RAW, MITIGATED)]
    handles += [first.plot([], [], ms=3.2, mew=0, **style)[0] for _, style in SERIES.values()]
    fig.legend(handles, ["Device, raw", "Device, mitigated", *(label for label, _ in SERIES.values())], loc="outside upper left", ncols=5, columnspacing=1.5)
    save(fig, "fig1")


if __name__ == "__main__":
    main()
