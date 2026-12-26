"""Fig. 4: the calculated correlation two chains apart for the two kinds of chains, and how fast the correlations form during the preparation."""
import numpy as np

from common import GRAY, INK, RUST, TEAL, plt, save
from compare import REPULSION, formed, wide_runs
from fig01_system import HIGHER, LOWER
from fig03_doping import bands, points


def band(ax, curves, times, color, label):
    curves = np.array(curves)
    ax.fill_between(times, curves.min(0), curves.max(0), color=color, alpha=0.22, lw=0)
    ax.plot(times, curves.mean(0), color=color, lw=1.4, label=label)


def main():
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9), layout="constrained")
    a.axhline(0, color=GRAY, lw=0.6)
    bands(a, "0,2 over low", "hopping", RUST, label=HIGHER)
    bands(a, "0,2 over high", "hopping", TEAL, label=LOWER)
    points(a, (0, 2), label="Experiment, all pairs")
    a.set(xlim=(10.5, 26.5), xticks=(12, 16, 20, 24), ylim=(-0.085, 0.115), xlabel="Doping (%)", ylabel="Hole correlation $g(d)-1$")
    a.set_title("a  Two chains apart")
    a.legend(loc="upper left", ncols=2)
    runs = list(wide_runs().values())
    times = [t for t in runs[0] if t != "thermal"]
    band(b, [[100 * formed(run, "0,1", t) for t in times] for run in runs], times, INK, "Neighbouring chains")
    band(b, [[100 * formed(run, name, t) for t in times] for run in runs for name in REPULSION], times, RUST, HIGHER)
    b.axhline(100, color=GRAY, lw=0.6)
    b.axvspan(-10, 0, color=GRAY, alpha=0.13, lw=0)
    b.set(xlabel="Time after the end of the ramp (ms)", ylabel="Part of the thermal correlation (%)", xlim=(-10, 20), ylim=(0, 160))
    b.set_title("b  During the preparation")
    b.legend(loc="lower right")
    b.text(-9.5, 151, "Ramp", va="center")
    b.text(0.5, 151, "Holding", va="center")
    save(fig, "fig4")


if __name__ == "__main__":
    main()
