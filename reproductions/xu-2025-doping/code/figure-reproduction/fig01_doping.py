"""Fig. 1: the four measured correlations against the doping, with the approximate simulation, the series expansion and the tensor networks."""
from common import BLUE, INK, RUST, TEAL, plt, save
from compare import DISTANCES, LARGE, NAMES, STARTS, expansion, measured, network, network_points, published

SHAPES = dict(zip(STARTS, (dict(fmt="s", mfc=BLUE), dict(fmt="s", mfc="white"), dict(fmt="^", mfc="white")), strict=True))


def main():
    fig, axes = plt.subplots(1, 4, figsize=(7.2, 2.75), layout="constrained")
    for ax, d2, letter in zip(axes, DISTANCES, "abcd", strict=True):
        for temperature, style in ((0, dict(ls="-", lw=1.3)), (0.1, dict(ls=(0, (4, 1.6)), lw=1))):
            doping, value, *_ = published("CP-AFQMC", temperature, d2)
            ax.plot(100 * doping, value, color=RUST, label=f"Approximate simulation, $T={temperature}t$" if temperature else "Approximate simulation, $T=0$", **style)
        doping, value, error, doping_err = measured(3, d2)
        ax.errorbar(100 * doping, value, xerr=100 * doping_err, yerr=error, fmt="o", mfc="white", color=INK, elinewidth=0.7, ms=3.6, zorder=4, label="Experiment")
        if d2 in DISTANCES[:2]:
            doping, value, error, doping_err = expansion(0.1, d2)
            ax.errorbar(100 * doping, value, xerr=100 * doping_err, yerr=error, fmt="D", color=TEAL, elinewidth=0.7, ms=3.2, zorder=6, label="Series expansion, $T=0.1t$")
        for start, shape in SHAPES.items():
            doping, value, error, _ = network_points(network(start=start, **LARGE), d2)
            ax.errorbar(100 * doping, value, yerr=error, color=BLUE, elinewidth=0.7, ms=3.4, mew=0.8, zorder=5, label=f"Tensor network, {start}", **shape)
        ax.set(xlim=(0, 23), ylim=(0, None), xticks=(0, 10, 20))
        ax.set_title(f"{letter}  Distance {NAMES[d2]}")
    axes[0].set_ylabel("Spin correlation, alternating sign")
    fig.supxlabel("Doping (%)", fontsize=8)
    entries = dict(zip(*reversed(axes[0].get_legend_handles_labels()), strict=True))
    fig.legend(entries.values(), entries, loc="outside upper left", ncols=3, columnspacing=1.8)
    save(fig, "fig1")


if __name__ == "__main__":
    main()
