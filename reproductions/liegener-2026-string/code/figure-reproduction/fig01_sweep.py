"""Fig. 1: density of particles and magnetic energy against the mass at g = 1.14, measured and calculated."""
import numpy as np

from common import FULL, INK, NAMES, STYLES, plt, read, save

PANELS = {"density": r"Density of particles $\rho$", "magnetic": r"Magnetic energy $\langle H_B\rangle$"}


def curve(largest, quantity, coupling="1.14"):
    """Mass and value along the ground state of the model with links up to spin `largest` / 2."""
    rows = [r for r in read("sweeps.csv") if r["twice_largest_spin"] == largest and r["coupling"] == float(coupling)]
    return np.array([[r["m"], r[quantity]] for r in rows]).T


def points(quantity, stage="REM+ODR+PS", coupling="1.14"):
    """Measured mass, value and error."""
    rows = [r for r in read("measured.csv") if (r["quantity"], r["stage"], r["coupling"]) == (quantity, stage, float(coupling))]
    return np.array([[r["m"], r["value"], r["error"]] for r in rows]).T


def main():
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9), layout="constrained")
    for ax, (quantity, label) in zip(axes, PANELS.items()):
        for largest, style in STYLES.items():
            ax.plot(*curve(largest, quantity), label=NAMES[largest], **style)
        m, value, error = points(quantity)
        ax.errorbar(m, value, yerr=error, fmt="o", ms=4.5, mfc="white", color=INK, elinewidth=0.8, zorder=4, label="Experiment")
        ax.set(xscale="log", xlim=(0.01, 130), xlabel="Mass $m$", ylabel=label)
    axes[0].text(0.012, 1.09, "string broken")
    axes[0].text(110, 0.07, "string intact", ha="right")
    axes[0].set_ylim(-0.12, 1.18)
    for largest, y in {1.0: -0.70, 2.0: -1.66, 3.0: -1.89, FULL: -2.13}.items():
        axes[1].text(110, y, NAMES[largest], ha="right")
    axes[1].set_ylim(-2.2, -0.55)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside upper left", ncols=5, columnspacing=1.6)
    save(fig, "fig1")


if __name__ == "__main__":
    main()
