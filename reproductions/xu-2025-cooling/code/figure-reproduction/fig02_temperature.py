"""Fig. 2: the squared staggered moment and the correlation of nearest neighbours against temperature, in the experiment and three theories."""
import numpy as np

from common import plt, read, save
from compare import TEMPERATURES, THEORIES, measured, moments, published, source, spins, virtual_hops
from fig01_correlations import LINES

SIMULATED = (0, 0.1, 0.15, 0.25)  # temperatures at which the published simulation has correlations at all distances, marked by diamonds


def moment_curves():
    """Temperatures and squared staggered moments of all theories."""
    scan = read("thermometer.csv")
    bare, corrected = np.transpose([moments(r) for r in scan])
    calibration = np.transpose([(r["x"], r["value"]) for r in source("calibration")])
    return {"heisenberg": ([r["T"] for r in scan], bare), "dressed": ([r["T"] for r in scan], corrected), "hubbard": calibration}


def neighbour_curves():
    """Temperatures and correlations of nearest neighbours, with the sign of antiferromagnetic order."""
    scan = read("thermometer.csv")
    corrected = [-virtual_hops(spins(t))[10, 11] for t in TEMPERATURES]
    return {"heisenberg": ([r["T"] for r in scan], [-r["nearest"] for r in scan]), "dressed": (TEMPERATURES, corrected),
            "hubbard": (SIMULATED, [published(t)[1] for t in SIMULATED])}


def crossing(curve, value):
    """Temperature at which a falling curve has a value, or nan if it never has."""
    t, y = map(np.asarray, curve)
    return np.interp(-value, -y, t) if y.min() <= value <= y.max() else np.nan


def main():
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.1), layout="constrained")
    moment = source("moment")[0]
    _, first, error = measured()
    for ax, curves, value, width, title in ((axes[0], moment_curves(), moment["value"], moment["err_lo"], "a  Squared staggered moment"),
                                            (axes[1], neighbour_curves(), first[0], error[0], "b  Correlation of nearest neighbours")):
        ax.axhspan(value - width, value + width, color="0.9", lw=0)
        ax.axhline(value, color="0.45", lw=0.7)
        for theory, (t, y) in curves.items():
            simulated = [k for k, x in enumerate(t) if x in SIMULATED]
            ax.plot(t, y, label=THEORIES[theory], markevery=simulated, **LINES[theory])
        ax.set(xlabel="Temperature $T/t$", xlim=(0, 0.252))
        ax.set_title(title)
    axes[0].set_ylim(0.04, 0.215)
    axes[1].set_ylim(0.26, 0.47)
    for theory in ("heisenberg", "hubbard"):
        t = crossing(moment_curves()[theory], moment["value"])
        axes[0].plot([t, t], [0.04, moment["value"]], color=LINES[theory]["color"], lw=0.7, ls=(0, (1, 1.5)))
        axes[0].plot(t, moment["value"], "o", ms=5, mfc="white", mec=LINES[theory]["color"], mew=1.1, zorder=5)
    axes[0].text(0.248, moment["value"] + 0.002, "experiment", ha="right", va="bottom", color="0.35")
    axes[1].text(0.248, first[0] + 0.0015, "experiment", ha="right", va="bottom", color="0.35")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="outside upper left", ncols=3, columnspacing=1.4)
    save(fig, "fig2")


if __name__ == "__main__":
    main()
