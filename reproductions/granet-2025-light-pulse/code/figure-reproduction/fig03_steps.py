"""Fig. 3: end of the pulse against the number of time steps into which it is divided, with the light on and off."""
from matplotlib.ticker import NullLocator

from common import GOLD, GRAY, plt, save
from compare import PULSE, predict, tables
from fig01_time import MITIGATED, RAW, SERIES
from table02_errors import QUANTITIES

STEPS = (2, 3, 4, 6, 12, 24)


def main():
    measured, circuits = tables()
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.8), sharex=True, layout="constrained")
    for letter, ax, name in zip("abc", axes, ("staggered", "doublons", "distance2")):
        ax.axhline(0, color="0.8", lw=0.5, zorder=0)
        for light, circuit in (("light", "light-2"), ("dark", "dark-2")):
            ax.plot(STEPS, [predict(circuits, f"{light}-{m}", PULSE, name)[0] for m in STEPS], ms=3.6, mew=0, **SERIES[circuit][1])
        ax.plot(12, predict(circuits, "light-12", PULSE, name)[0], "D", ms=5.5, mew=0, color=GOLD, zorder=5)
        for suffix, x, style in (("", 1.85, RAW), ("_mitigated", 1.68, MITIGATED)):
            if ("pulse", name + suffix) in measured:
                value, error = measured["pulse", name + suffix]
                ax.errorbar(x, value, yerr=error, **style)
        ax.set_title(f"{letter}  {QUANTITIES[name]}")
        ax.set(xscale="log", xlim=(1.5, 30), ylim=(-0.02, None), xlabel="Time steps in the pulse")
        ax.set_xticks(STEPS, map(str, STEPS))
        ax.xaxis.set_minor_locator(NullLocator())
    axes[0].set_ylabel("Per site")
    axes[1].axhline(0.25, color=GRAY, lw=0.7, ls=(0, (1, 2)), zorder=1)
    axes[1].text(29, 0.256, "random state", color=GRAY, ha="right")
    first = axes[0]
    handles = [first.errorbar([], [], yerr=[], **style) for style in (RAW, MITIGATED)]
    handles += [first.plot([], [], ms=3.6, mew=0, **SERIES[c][1])[0] for c in ("light-2", "dark-2")]
    handles += [first.plot([], [], "D", ms=5.5, mew=0, color=GOLD)[0]]
    fig.legend(handles, ["Device, raw", "Device, mitigated", "Calculated, with light", "Calculated, without light", "Pulse in 12 steps"],
               loc="outside upper left", ncols=5, columnspacing=1.3)
    save(fig, "fig3")


if __name__ == "__main__":
    main()
