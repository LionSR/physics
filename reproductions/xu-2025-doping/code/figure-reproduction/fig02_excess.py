"""Fig. 2: excess over the approximate simulation at each distance, at low temperature and at the lowest temperature of the exact simulation."""
import numpy as np

from common import BLUE, INK, TEAL, plt, save
from compare import DISTANCES, LARGE, NAMES, SMALL, average, excess, expansion, inside, measured, network, network_points, published, warm
from fig01_doping import SHAPES

EXACT = 0.25   # lowest temperature of the exact simulation


def main():
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9), layout="constrained", sharey=True)
    x = np.arange(len(DISTANCES))
    cold, hot = axes

    def points(ax, shift, results, **style):
        value, error = np.transpose(results)
        ax.errorbar(x[:len(value)] + shift, value, yerr=error, elinewidth=0.8, **style)

    experiment = dict(fmt="o", mfc="white", color=INK, ms=4.2, zorder=4)
    series = dict(fmt="D", color=TEAL, ms=3.6)
    points(cold, -0.36, [average(*excess(measured(3, d2), 0, d2)) for d2 in DISTANCES], label="Experiment, mean of six clouds", **experiment)
    points(cold, -0.22, [average(*excess(expansion(0.1, d2), 0.1, d2)) for d2 in DISTANCES[:2]], label="Series expansion, $T=0.1t$, mean of 3 dopings", **series)
    for shift, (start, shape) in zip((-0.06, 0.08, 0.22), SHAPES.items(), strict=True):
        states = network(start=start, **LARGE)
        label = f"Tensor network, {start}" + (f", mean of {len(states)} dopings" if len(states) > 1 else "")
        points(cold, shift, [average(*excess(network_points(states, d2), 0, d2)) for d2 in DISTANCES], color=BLUE, ms=3.6, mew=0.8, label=label, **shape)
    optimized = network(**SMALL)
    points(cold, 0.36, [average(*excess(network_points(optimized, d2), 0, d2)) for d2 in DISTANCES], fmt="x", color=BLUE, ms=4, label="Tensor network, full stripes, optimized, 8 × 8 sites")
    points(hot, -0.16, [average(*excess(warm(0.264, d2), 0.264, d2)) for d2 in DISTANCES], label="Experiment, warmer atoms, mean of 3 dopings", **experiment)
    points(hot, 0, [average(*excess(inside(expansion(EXACT, d2)), EXACT, d2)) for d2 in DISTANCES[:2]], label="Series expansion, mean of 2 dopings", **series)
    points(hot, 0.16, [average(*excess(inside(published("DQMC", EXACT, d2)), EXACT, d2)) for d2 in DISTANCES], label="Exact simulation, mean of 4 dopings", **{**series, "mfc": "white"})
    for ax, title in ((cold, "a  Cold atoms, $T$ at most about $0.1t$"), (hot, f"b  Warmer atoms, $T={EXACT}t$")):
        ax.axhline(0, color="0.5", lw=0.6)
        ax.set(xticks=x, xticklabels=[NAMES[d2] for d2 in DISTANCES], xlabel="Distance (sites)", xlim=(-0.5, 3.5))
        ax.set_title(title)
        ax.legend(loc="upper left", fontsize=6.5)
    cold.set(ylabel="Correlation minus\napproximate simulation", ylim=(-0.025, 0.093))
    save(fig, "fig2")


if __name__ == "__main__":
    main()
